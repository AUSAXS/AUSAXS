#include <md/programs/all.h>
#include <md/simulate/SimulateBuffer.h>
#include <md/simulate/SimulateMolecule.h>
#include <md/simulate/SimulateSAXS.h>
#include <settings/MDSettings.h>
#include <settings/GeneralSettings.h>
#include <settings/SettingsIO.h>
#include <io/ExistingFile.h>
#include <constants/Version.h>
#include <utility/Console.h>

#include <CLI/CLI.hpp>

using namespace ausaxs;
using namespace ausaxs::md;

int main(int argc, char const *argv[]) {
    io::ExistingFile s_pdb, s_settings;
    CLI::App app{"MD simulation pipeline."};
    app.add_option("input", s_pdb, "PDB structure file.")->required()->check(CLI::ExistingFile);
    auto p_settings = app.add_option("-s,--settings", s_settings, "Path to the settings file.")->check(CLI::ExistingFile)->group("General options");
    app.add_flag_callback("--licence", [] () {std::cout << constants::licence << std::endl; exit(0);}, "Print the licence.");
    CLI11_PARSE(app, argc, argv);

    // if a settings file was provided
    if (p_settings->count() != 0) {
        settings::read(s_settings);     // read it
        CLI11_PARSE(app, argc, argv);   // re-parse the command line arguments so they take priority
    } else {                            // otherwise check if there is a settings file in the same directory
        if (settings::discover({"."})) {
            CLI11_PARSE(app, argc, argv);
        }
    }
    if (!gmx().valid_executable()) {
        throw except::io_error("Invalid GROMACS path \"" + settings::md::gmx_path + "\"");
    }
    settings::general::output += "md/single_mol_sim/" + s_pdb.stem() + "/";

    if (io::Folder tmp("temp/md"); !tmp.exists()) {tmp.create();}
    gmx::gmx::set_logfile(settings::general::output + "output.log", settings::general::output + "cmd.log");
    PDBFile pdb(s_pdb);

    SystemSettings ss {
        .forcefield = option::Forcefield::AMBER99SB_ILDN,
        .watermodel = option::WaterModel::TIP4P2005,
        .boxtype = option::BoxType::DODECAHEDRON,
        .cation = option::Cation::NA,
        .anion = option::Anion::CL,
        .custom_options = {
            {"vsites", "true"},
            {"editconf extend", "0.85"},
            {"backbone_restraints", "false"},
        },
    };

    // We are essentially using GROMACS as a Monte Carlo sampler here, so we do not care about physical accuracy at all. 
    // The following settings are therefore tuned for maximum performance and fast decorrelation. 
    auto mdp_prod = mdp::templates::production::mol()
        .add(MDPOptions::integrator = "sd")
        .add(MDPOptions::dt = "0.004")
        .add(MDPOptions::nsteps = "250000000")
        .add(MDPOptions::define = "") // remove posresbackbone

        // stochastic dynamics settings to get good sampling without caring about physical accuracy at all
        .add(MDPOptions::tau_t = "3")
        .add(MDPOptions::ref_t = "300")
        .add(MDPOptions::tc_grps = "System")

        // constraints and vsites to allow for a large time step
        .add(MDPOptions::constraints = "all-bonds")
        .add(MDPOptions::constraint_algorithm = "lincs")
        .add(MDPOptions::lincs_order = "4")
        .add(MDPOptions::lincs_iter = "2")

        // non-bonded settings to speed up the simulation, since we do not care about accuracy
        .add(MDPOptions::coulombtype = "Reaction-Field")
        .add(MDPOptions::rcoulomb = "0.8")
        .add(MDPOptions::vdw_type = "Cutoff")
        .add(MDPOptions::rvdw = "0.8")
        .add(MDPOptions::dispcorr = "no")
        .add(MDPOptions::cutoff_scheme = "Verlet")
        .add(MDPOptions::nstlist = "100")
        .add(MDPOptions::verlet_buffer_drift = "0.01")

        // ensemble and com motion
        .add(MDPOptions::pcoupl = "no")
        .add(MDPOptions::tcoupl = "no")
        .add(MDPOptions::comm_mode = "linear")
        .add(MDPOptions::nstcomm = "100")

        // write frames often to get good sampling, while ensuring they are still uncorrelated
        .add(MDPOptions::nstxout_compressed = 100)
    ; 
    auto mdp_prod_file = mdp_prod.write(settings::general::output + "mdp/mol.mdp");
    auto mdp_eq = mdp_prod.add(MDPOptions::nsteps = "50000");
    auto mdp_eq_file = mdp_eq.write(settings::general::output + "mdp/mol_eq.mdp");

    auto molecule = simulate_molecule({
        .system = ss,
        .pdbfile = pdb,
        .mdp_equilibration = mdp_eq_file,
        .mdp_production = mdp_prod_file,
        // lusiTemplate.sh passes "-nt 12", which only thread-MPI builds accept;
        // the gmx on PATH here is an MPI build, so it aborts with "Setting the
        // total number of threads is only supported with thread-MPI". The MPI
        // template passes "-ntomp 12" instead, which is what plumed.cpp already
        // uses for its minimization step on this machine.
        .minimize_runner = executor::templated::construct("temp/md/lusiTemplateMPI.sh"),
//        .equilibrate_runner = executor::templated::construct("temp/md/lusiTemplate.sh"),
        .equilibrate_runner = executor::slurm::construct("temp/md/SmaugTemplateSampling.sh", pdb.stem() + "_eq"),
        .production_runner = executor::slurm::construct("temp/md/SmaugTemplateSampling.sh", pdb.stem() + "_prod"),
    });
    auto res = molecule.job->result();
    
    // remove waters from xtc and gro; we don't need them anymore
    auto[index] = md::select(res.gro)
        .group("Protein")
        .output(settings::general::output + "final.ndx")
    .run();

    trjconv(res.xtc)
        .runfile(settings::general::output + "/protein/prod/prod.tpr")
        .output(settings::general::output + "final.xtc")
        .pbc("whole")
        .index(index)
    .run();

    editconf(res.gro)
        .index(index)
        .output(settings::general::output + "final.gro")
    .run();

    index.remove();
    return 0;
} 
