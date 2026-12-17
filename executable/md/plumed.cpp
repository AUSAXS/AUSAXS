#include <md/simulate/GMXOptions.h>
#include <md/programs/all.h>
#include <md/programs/mdrun/MDExecutor.h>
#include <settings/MDSettings.h>
#include <settings/GeneralSettings.h>
#include <settings/SettingsIO.h>
#include <io/ExistingFile.h>
#include <constants/Version.h>
#include <utility/Console.h>

#include <CLI/CLI.hpp>

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ausaxs;
using namespace ausaxs::md;

static std::pair<int, int> find_all_atoms(const GROFile& gro) {
    std::ifstream f(gro.absolute_path());
    if (!f) {throw std::runtime_error("find_all_atoms: cannot open " + gro.path());}

    std::string line;
    std::getline(f, line); // title line
    std::getline(f, line); // atom count line

    int first_atom = 1, last_atom = -1, atom_idx = 0;
    while (std::getline(f, line)) {
        if (line.size() < 20) {break;} // The last (box) line is shorter than a real atom line; stop there.

        // GRO format: cols 10-14 (5 chars) hold the atom name, left-padded.
        std::string atom_name = line.substr(10, 5);
        // Trim whitespace
        auto trim = [](std::string& s) {
            s.erase(0, s.find_first_not_of(' '));
            auto last = s.find_last_not_of(' ');
            if (last != std::string::npos) {s.erase(last + 1);}
        };
        trim(atom_name);

        if (atom_name == "OW") { // first solvent
            last_atom = atom_idx;
            break;
        }
        ++atom_idx;
    }
    return {first_atom, last_atom};
}

static std::pair<int, int> find_terminal_ca_atoms(const GROFile& gro) {
    std::ifstream f(gro.absolute_path());
    if (!f) {throw std::runtime_error("find_terminal_ca_atoms: cannot open " + gro.path());}

    std::string line;
    std::getline(f, line); // title line
    std::getline(f, line); // atom count line

    int first_ca = -1, last_ca = -1, atom_idx = 0;
    while (std::getline(f, line)) {
        if (line.size() < 20) {break;} // The last (box) line is shorter than a real atom line; stop there.
        ++atom_idx;

        // GRO format: cols 10-14 (5 chars) hold the atom name, left-padded.
        std::string atom_name = line.substr(10, 5);
        // Trim whitespace
        auto trim = [](std::string& s) {
            s.erase(0, s.find_first_not_of(' '));
            auto last = s.find_last_not_of(' ');
            if (last != std::string::npos) {s.erase(last + 1);}
        };
        trim(atom_name);

        if (atom_name == "CA") {
            if (first_ca == -1) {first_ca = atom_idx;}
            last_ca = atom_idx;
        }
    }
    return {first_ca, last_ca};
}

enum class constraint_type { ete, rg};
// ---------------------------------------------------------------------------
// Generate the PLUMED input file content.
//
// The bias computes the end-to-end distance (atom1 to atom2) for each replica,
// averages it with ENSEMBLE across all N replicas, then applies a MaxEnt
// restraint that drives <ete> → target_d_nm.
//
// MAXENT parameter guide:
//   AT     - target value for the ensemble-averaged CV (nm)
//   KAPPA  - learning rate for the Lagrange multiplier λ (kJ/mol/nm^2 × ps^-1)
//            A larger value tracks the target more aggressively.
//   TEMP   - simulation temperature (K)
//   TAU    - memory time for the running average of <CV> (ps); controls the
//            timescale over which ensemble averages are accumulated.
// ---------------------------------------------------------------------------
static std::string make_plumed_input(
        int atom1, int atom2,
        double target_d_nm, double kappa, double tau,
        int n_replicas, constraint_type type
) {
    std::ostringstream s;
    std::string cv_name = (type == constraint_type::ete) ? "ete" : "rg";
    std::string long_name = (type == constraint_type::ete) ? "end-to-end distance" : "radius of gyration";
    std::string ens_name = "ens_" + cv_name;

    s << "# PLUMED input: MaxEnt bias on the ensemble-averaged " << long_name << "\n"
      << "# N replicas: " << n_replicas << "  |  target <" << cv_name << ">: " << target_d_nm << " nm\n\n";

    // Keep molecule whole across PBC up to the last atom.
    s << "WHOLEMOLECULES ENTITY0=1-" << atom2 << "\n\n";

    // Per-replica CV.
    s << "# " << long_name << " for this replica\n";
    if (type == constraint_type::ete) {
        s << cv_name << ": DISTANCE ATOMS=" << atom1 << "," << atom2 << "\n\n";
    } else {
        s << cv_name << ": GYRATION_FAST TYPE=RADIUS ATOMS=1-" << atom2 << "\n\n";
    }

    // Replica-averaged CV.
    s << "# Ensemble average over all " << n_replicas << " replicas\n"
      << ens_name << ": ENSEMBLE ARG=" << cv_name << "\n\n";

    // Maximum entropy restraint.
    s << "# MaxEnt restraint: adapts lambda so that <" << cv_name << "> = " << target_d_nm << " nm\n"
      << "MAXENT ...\n"
      << "  LABEL=restraint\n"
      << "  ARG=" << ens_name << "." << cv_name << "\n"
      << "  TYPE=EQUAL\n"
      << "  AT=" << target_d_nm << "\n"
      << "  KAPPA=" << kappa << "\n"
      << "  TAU=" << tau << "\n"
      << "  SIGMA=0\n"
      << "... MAXENT\n\n";

    // Output.
    s << "# Write per-replica " << long_name << ", ensemble average, and lambda to COLVAR\n"
      << "PRINT ARG=" << cv_name << "," << ens_name << "." << cv_name << ",restraint.* STRIDE=100 FILE=COLVAR\n";

    return s.str();
}

// ===========================================================================
int main(int argc, char const* argv[]) {
    io::ExistingFile s_pdb, s_settings;
    int    N           = 4;
    long   nsteps      = 5000000;  // prod steps; override with --nsteps for quick debug runs
    double target_d    = 3.0;   // nm
    double kappa       = 1000;  // kJ/mol/nm² per ps (lambda learning rate)
    double tau         = 1000;
    std::string constraint_str = "ete";

    CLI::App app{"GROMACS+PLUMED multi-replica MaxEnt end-to-end distance bias."};
    app.add_option("input", s_pdb, "PDB structure file.")->required()->check(CLI::ExistingFile);
    app.add_option("-N,--replicas",  N,         "Number of replicas (default: 4).")->default_val(4);
    app.add_option("-d,--distance",  target_d,  "Target ensemble-averaged end-to-end distance (nm).")->required();
    app.add_option("--nsteps",       nsteps,    "Production steps (default: 500000; use a small value for debugging).");
    app.add_option("--kappa",        kappa,     "MaxEnt lambda learning rate (kJ/mol/nm²/ps).");
    app.add_option("--tau",          tau,       "Ramping time")->default_val(1000);
    app.add_option("--constraint",   constraint_str, "Constraint type: 'ete' for end-to-end distance (default) or 'rg' for radius of gyration.");

    auto p_settings = app.add_option("-s,--settings", s_settings, "Path to the settings file.")->check(CLI::ExistingFile);
    app.add_flag_callback("--licence", [] () {std::cout << constants::licence << std::endl; exit(0);}, "Print the licence.");
    CLI11_PARSE(app, argc, argv);

    if (p_settings->count() != 0) {
        settings::read(s_settings);
        CLI11_PARSE(app, argc, argv);
    } else {
        if (settings::discover({"."})) {
            CLI11_PARSE(app, argc, argv);
        }
    }
    constraint_type constraint = constraint_str == "ete" ? constraint_type::ete : constraint_type::rg;

    if (!gmx().valid_executable()) {throw except::io_error("Invalid GROMACS path \"" + settings::md::gmx_path + "\"");}

    // Solvation, minimization and equilibration depend only on the structure,
    // not on (N, target, kappa, tau), so they are built once per system in a
    // shared _prep/<stem>/ directory and reused by every subsequent run of it.
    // Runs of the same system must therefore be launched sequentially; runs of
    // different systems are independent and may go in parallel.
    std::string prep_dir = settings::general::output + "md/plumed_maxent/_prep/" + s_pdb.stem() + "/";
    settings::general::output += "md/plumed_maxent/" + constraint_str + "/" + s_pdb.stem() + "_N" + std::to_string(N) + "_d" + std::to_string(int(target_d*100)) + "_k" + std::to_string(int(kappa)) + "_t" + std::to_string(int(tau)) + "/";
    if (io::Folder tmp("temp/md"); !tmp.exists()) {tmp.create();}
    gmx::gmx::set_logfile(settings::general::output + "output.log", settings::general::output + "cmd.log");

    PDBFile pdb(s_pdb);
    console::print_info("\nMaxEnt multi-replica simulation for " + pdb.filename() + " (" + std::to_string(N) + " replicas, target d = " + std::to_string(target_d) + " nm)");

    std::unique_ptr<executor::type> em_runner = executor::templated::construct("temp/md/lusiTemplateMPI.sh");
    std::unique_ptr<executor::type> eq_runner = executor::templated::construct("temp/md/lusiTemplateMPI.sh");
    std::unique_ptr<executor::type> prod_runner = executor::multi::slurm(N, "temp/md/SmaugTemplateMPI.sh", "plumed");

    //##################################//
    //###      SYSTEM PARAMETERS     ###//
    //##################################//
    SystemSettings ss {
        .forcefield = option::Forcefield::AMBER99SB_ILDN,
        .watermodel = option::WaterModel::TIP4P2005,
        .boxtype    = option::BoxType::DODECAHEDRON,
        .cation     = option::Cation::NA,
        .anion      = option::Anion::CL,
        .custom_options = {
            {"vsites",            "true"},
            {"editconf extend",   "0.85"},
            {"backbone_restraints","false"},
        },
    };

    auto ff = option::IForcefield::construct(ss.forcefield);
    auto wm = option::IWaterModel::construct(ss.watermodel);

    //##################################//
    //###        PRODUCTION MDP      ###//
    //##################################//
    // Stochastic dynamics (sd) for good conformational sampling without
    // caring about physical accuracy; large time step via virtual sites and
    // all-bonds constraints. See single_mol_sim.cpp for rationale.
    auto mdp_prod = mdp::templates::production::mol()
        .add(MDPOptions::integrator          = "sd")
        .add(MDPOptions::dt                  = "0.004")
        .add(MDPOptions::nsteps              = std::to_string(nsteps))
        .add(MDPOptions::define              = "")   // remove posresbackbone

        .add(MDPOptions::tau_t               = "3")
        .add(MDPOptions::ref_t               = "300")
        .add(MDPOptions::tc_grps             = "System")

        .add(MDPOptions::constraints         = "all-bonds")
        .add(MDPOptions::constraint_algorithm= "lincs")
        .add(MDPOptions::lincs_order         = "4")
        .add(MDPOptions::lincs_iter          = "2")

        .add(MDPOptions::coulombtype         = "Reaction-Field")
        .add(MDPOptions::rcoulomb            = "0.8")
        .add(MDPOptions::vdw_type            = "Cutoff")
        .add(MDPOptions::rvdw                = "0.8")
        .add(MDPOptions::dispcorr            = "no")
        .add(MDPOptions::cutoff_scheme       = "Verlet")
        .add(MDPOptions::nstlist             = "100")
        .add(MDPOptions::verlet_buffer_drift = "0.01")

        .add(MDPOptions::pcoupl              = "no")
        .add(MDPOptions::tcoupl              = "no")
        .add(MDPOptions::comm_mode           = "linear")
        .add(MDPOptions::nstcomm             = "100")

        .add(MDPOptions::nstxout_compressed  = 5000)
    ;

    //##################################//
    //###           SETUP            ###//
    //##################################//
    // Shared across every run of this system (structure-dependent only).
    io::Folder setup_path = prep_dir + "setup/";
    io::Folder em_path    = prep_dir + "em/";
    io::Folder eq_path    = prep_dir + "eq/";
    io::Folder prep_mdp   = prep_dir + "mdp/";
    // Per-run (prod.mdp carries nsteps, which the sweep varies).
    io::Folder mdp_folder = settings::general::output + "mdp/";
    setup_path.create(); em_path.create(); eq_path.create();
    prep_mdp.create(); mdp_folder.create();
    auto mdp_prod_file = mdp_prod.write(mdp_folder + "prod.mdp");

    GROFile solv_ion(setup_path + "solv_ion.gro");
    TOPFile top(setup_path + "topol.top");

    if (!solv_ion.exists() || !top.exists()) {
        GROFile conf(setup_path + "conf.gro");
        if (!conf.exists()) {
            console::print_text("Converting structure to GROMACS format...");
            auto cmd = pdb2gmx(pdb)
                .output(setup_path)
                .ignore_hydrogens()
                .water_model(wm.get())
                .forcefield(ff.get())
                .virtual_sites();
            auto [conf_out, top_out, posre] = cmd.run();
        } else {
            console::print_text("Reusing previously generated GROMACS structure.");
        }

        console::print_text("Generating unit cell...");
        auto [uc] = editconf(conf)
            .output(setup_path + "uc.gro")
            .box_type(ss.boxtype)
            .extend(0.85)
        .run();

        console::print_text("Solvating unit cell...");
        auto [solv] = solvate(uc)
            .output(setup_path + "solv.gro")
            .solvent(ff.get(), wm.get())
            .radius(0.2)
            .topology(top)
        .run();

        // Temporary empty MDP for ion addition
        MDPFile mdp_empty(setup_path + "empty.mdp"); mdp_empty.create();
        auto [ions_tpr] = grompp(mdp_empty, top, solv)
            .output(setup_path + "ions.tpr")
            .warnings(1)
        .run();
        mdp_empty.remove();

        console::print_text("Adding ions...");
        genion(ions_tpr)
            .output(solv_ion)
            .topology(top)
            .neutralize()
            .cation(ss.cation)
            .anion(ss.anion)
            .ion_group("SOL")
        .run();
    } else {
        console::print_text("Reusing previously generated system setup.");
    }

    //##################################//
    //###     ENERGY MINIMIZATION    ###//
    //##################################//
    GROFile emgro(em_path + "em.gro");
    if (!emgro.exists()) {
        console::print_text("Running energy minimization...");
        MDPFile mdp_em = mdp::templates::minimize::base().write(prep_mdp + "em.mdp");
        auto [emtpr] = grompp(mdp_em, top, solv_ion)
            .output(em_path + "em.tpr")
            .restraints(solv_ion)
        .run();
        mdrun(emtpr)
            .output(em_path, "/em")
        .run(std::move(em_runner))->wait();
    } else {
        console::print_text("Reusing previously generated energy minimization.");
    }

    //##################################//
    //###       EQUILIBRATION        ###//
    //##################################//
    GROFile eqgro(eq_path + "eq.gro");
    NDXFile index(eq_path + "index.ndx");
    if (!eqgro.exists()) {
        console::print_text("Running equilibration...");
        auto [_] = make_ndx(emgro).output(index).run();

        // Ensure "Water_and_Ions" group exists (may be absent if no ions were added).
        if (!index.contains("Water_and_Ions")) {
            auto [tmp] = md::select(emgro)
                .output("tmp.ndx")
                .define("\"Water_and_Ions\" group \"Water\"")
            .run();
            index.append_file(tmp);
            tmp.remove();
        }

        MDPFile mdp_eq = mdp_prod
            .add(MDPOptions::nsteps = "50000")
        .write(prep_mdp + "eq.mdp");

        auto [eqtpr] = grompp(mdp_eq, top, emgro)
            .output(eq_path + "eq.tpr")
            .index(index)
            .restraints(emgro)
            .warnings(1)
        .run();
        mdrun(eqtpr)
            .output(eq_path, "/eq")
        .run(std::move(eq_runner))->wait();
    } else {
        console::print_text("Reusing previously generated equilibration.");
    }

    //##################################//
    //###   END-TO-END ATOM INDICES  ###//
    //##################################//
    int first_atom, last_atom;
    if (constraint == constraint_type::ete) {
        std::tie(first_atom, last_atom) = find_terminal_ca_atoms(eqgro);
        if (first_atom == -1 || last_atom == -1) {
            throw std::runtime_error("Could not find CA atoms in " + eqgro.path() + " for end-to-end distance constraint. Make sure the input structure has CA atoms and is correctly processed through the setup steps.");
        }
        console::print_text("Identified terminal CA atoms for end-to-end distance constraint: "
            + std::to_string(first_atom) + " and " + std::to_string(last_atom) + ".");
    } else {
        std::tie(first_atom, last_atom) = find_all_atoms(eqgro);
        console::print_text("Identified " + std::to_string(last_atom)
            + " atoms in the molecule for radius of gyration calculation.");
    }

    //##################################//
    //###        PLUMED FILE         ###//
    //##################################//
    io::File plumed_file(settings::general::output + "plumed.dat");
    {
        std::ofstream out(plumed_file.path());
        if (!out) {throw std::runtime_error("Could not create PLUMED input file at " + plumed_file.path());}
        out << make_plumed_input(first_atom, last_atom, target_d, kappa, tau, N, constraint);
    }
    console::print_text("PLUMED input written to " + plumed_file.path());

    //##################################//
    //###   REPLICA DIRECTORIES      ###//
    //##################################//
    // Each replica gets its own sub-directory containing a TPR file.
    // GROMACS -multidir requires all TPR files to have the same deffnm.
    io::Folder prod_base(settings::general::output + "prod/");
    prod_base.create();

    std::vector<io::Folder> rep_dirs;

    for (int i = 0; i < N; ++i) {
        io::Folder rep_dir(prod_base + ("rep" + std::to_string(i)));
        rep_dir.create();

        TPRFile rep_tpr(rep_dir + "prod.tpr");
        if (!rep_tpr.exists()) {
            grompp(mdp_prod_file, top, eqgro)
                .output(rep_tpr)
                .index(index)
                .warnings(1)
            .run();
        }

        rep_dirs.push_back(rep_dir);
    }

    //##################################//
    //###   MULTI-REPLICA MDRUN      ###//
    //##################################//
    // gmx mdrun with -multidir sets up N independent replicas communicating
    // through PLUMED. Each replica reads prod.tpr from its own directory and
    // writes output files (prod.xtc, prod.gro, …) there.
    //
    // The PLUMED ENSEMBLE action exchanges CV values between replicas every
    // step, so they must all be on the same compute node (MPI ranks) or
    // connected via the PLUMED multi-sim infrastructure.
    // prod.gro is only written when mdrun completes, so it marks a finished
    // run; prod/job.sh is written when the executor is constructed, so it marks
    // one that has already been submitted. Between them the three states are
    // distinguishable without tracking job ids.
    bool prod_done = true;
    for (const auto& rep_dir : rep_dirs) {
        if (!GROFile(rep_dir + "prod.gro").exists()) {prod_done = false; break;}
    }

    if (!prod_done) {
        if (SHFile(prod_base + "job.sh").exists()) {
            console::print_text("Production run already submitted; waiting on the scheduler."
                "\n  Re-run this command once it has finished to post-process.");
            return 0;
        }

        console::print_info("Submitting " + std::to_string(N)
            + "-replica PLUMED MaxEnt production run...");

        auto job = mdrun()
            .multidir(rep_dirs)
            .plumed(plumed_file)
            .run_multi(std::move(prod_runner));
        job->submit();

        console::print_info("Submitted. Re-run this command once the job has finished"
            " to strip and re-center the trajectories.");
        return 0;
    }
    console::print_text("Reusing previously generated production run.");

    //##################################//
    //###      POST-PROCESSING       ###//
    //##################################//
    // Strip solvent and re-center each replica trajectory.
    console::print_text("Post-processing replica trajectories...");
    for (int i = 0; i < N; ++i) {
        const auto& rep_dir = rep_dirs[i];
        GROFile prodgro(rep_dir + "prod.gro");
        XTCFile prodxtc(rep_dir + "prod.xtc");
        TPRFile prodtpr(rep_dir + "prod.tpr");

        if (XTCFile(rep_dir + "protein.xtc").exists()) {
            console::print_text("Reusing previously post-processed rep" + std::to_string(i) + ".");
            continue;
        }

        auto [ndx_protein] = md::select(prodgro)
            .group("Protein")
            .output(rep_dir + "protein.ndx")
        .run();

        trjconv(prodxtc)
            .group("Protein")   // echo "Protein 0 |" for center + output groups
            .center()
            .pbc("mol")
            .runfile(prodtpr)
            .index(ndx_protein)
            .output(rep_dir + "protein.xtc")
        .run();

        editconf(prodgro)
            .index(ndx_protein)
            .output(rep_dir + "protein.gro")
        .run();

        ndx_protein.remove();
    }

    console::print_info("Done. Results in " + settings::general::output
        + "\n  Trajectories : prod/rep{i}/protein.xtc"
        + "\n  PLUMED output: prod/rep{i}/COLVAR");
    return 0;
}
