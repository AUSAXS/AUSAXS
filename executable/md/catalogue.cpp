/*
This software is distributed under the GNU Lesser General Public License v3.0.
For more information, please refer to the LICENSE file in the project root.
*/

/**
 * Hydration-shell MD catalogue: many restrained explicit-solvent runs, each with its own buffer run, set up so a
 * cluster can work through them unattended.
 *
 *   catalogue prepare <selected> -o <runs>    set up every system on the frontend; nothing is submitted
 *   catalogue submit  <runs> [--go]           submit what is prepared and not queued, finished or failed (dry run without --go)
 *   catalogue status  <runs>                  progress, rates and failures of every run; writes <runs>/status.tsv
 *
 * <selected> holds one folder per system, <name>/<name>.pdb (the layout written by the catalogue's select.py).
 * Each system gets <runs>/<name>/{molecule,buffer}/ with setup/ em/ eq/ prod/ mdp/ and a job.sh.
 *
 * The frontend does everything that needs no GPU: PDB cleaning, pdb2gmx, box, solvent, ions, index groups, backbone
 * restraints, mdp files and the energy-minimisation tpr. Each job.sh then runs EM -> equilibration -> production on
 * one GPU, calling grompp itself between the stages. A job that hits the wall-time limit resubmits itself and continues
 * from its checkpoint; a job that fails writes FAILED and stops. Re-running prepare skips finished steps, so it is safe
 * to repeat after fixing a structure.
 *
 * Molecule and buffer share the unit cell, step count and output interval, as the gromacs-swaxs rerun requires equal
 * frame counts and the envelope must fit in the buffer box.
 */

#include <md/programs/all.h>
#include <md/programs/options/forcefields/IForcefield.h>
#include <md/programs/options/water_models/IWaterModel.h>
#include <md/utility/files/MDPCreator.h>
#include <md/simulate/GMXOptions.h>
#include <settings/MDSettings.h>
#include <settings/GeneralSettings.h>
#include <settings/SettingsIO.h>
#include <io/ExistingFile.h>
#include <utility/Console.h>

#include <CLI/CLI.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace ausaxs;
using namespace ausaxs::md;
namespace fs = std::filesystem;

namespace {
    //##################################//
    //###          HELPERS           ###//
    //##################################//
    std::string read_file(const fs::path& p) {
        std::ifstream in(p);
        std::stringstream ss; ss << in.rdbuf();
        return ss.str();
    }

    void write_file(const fs::path& p, const std::string& contents) {
        fs::create_directories(p.parent_path());
        std::ofstream out(p);
        out << contents;
    }

    std::string trim(std::string s) {
        auto b = s.find_first_not_of(" \t\r\n");
        if (b == std::string::npos) {return "";}
        auto e = s.find_last_not_of(" \t\r\n");
        return s.substr(b, e - b + 1);
    }

    std::string upper(std::string s) {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {return std::toupper(c);});
        return s;
    }

    bool contains(const std::string& s, const std::string& sub) {return s.find(sub) != std::string::npos;}

    std::string fmt(double v, int precision) {
        std::ostringstream ss; ss << std::fixed << std::setprecision(precision) << v;
        return ss.str();
    }

    // Stable across platforms and compilers, unlike std::hash, so seeds are reproducible.
    std::uint32_t seed_from_name(const std::string& name) {
        std::uint32_t h = 2166136261u;
        for (unsigned char c : name) {h ^= c; h *= 16777619u;}
        return h % 2000000000u + 1;
    }

    std::vector<std::string> system_names(const fs::path& dir, const std::vector<std::string>& only) {
        std::vector<std::string> names;
        if (!fs::is_directory(dir)) {throw std::runtime_error("not a directory: " + dir.string());}
        for (auto& e : fs::directory_iterator(dir)) {
            if (!e.is_directory()) {continue;}
            auto n = e.path().filename().string();
            if (!only.empty() && std::find(only.begin(), only.end(), n) == only.end()) {continue;}
            names.push_back(n);
        }
        std::sort(names.begin(), names.end());
        return names;
    }

    //##################################//
    //###        PDB CLEANING        ###//
    //##################################//
    // Rewrites deposited models into names amber99sb-ildn's pdb2gmx accepts. Everything changed is listed in the
    // returned notes so a failure later can be traced back to it.
    struct CleanResult {std::string pdb; std::vector<std::string> notes;};

    std::string pad_resname(const std::string& r) {
        // columns 18-21 (0-based 17-20): right-justified 3-character name plus the spare column
        if (r.size() >= 4) {return r.substr(0, 4);}
        std::string s = std::string(3 - std::min<std::size_t>(3, r.size()), ' ') + r;
        return s + " ";
    }

    std::string pad_atomname(const std::string& a) {
        if (a.size() >= 4) {return a.substr(0, 4);}
        std::string s = " " + a;
        return s + std::string(4 - s.size(), ' ');
    }

    // Nucleotide names -> the generic names amber's r2b tables map to terminal / internal building blocks.
    // Returns "" if not a nucleotide.
    std::string nucleotide_name(const std::string& r) {
        static const std::set<char> rna = {'A', 'C', 'G', 'U'}, dna = {'A', 'C', 'G', 'T', 'U'};
        std::string n = r;
        if (!n.empty() && (n.back() == '5' || n.back() == '3' || n.back() == 'N') && n.size() >= 2) {n.pop_back();}
        if (n.size() == 1 && rna.count(n[0])) {return n;}                      // A, G5, U3, ...
        if (n.size() == 1 && n[0] == 'T') {return "DT";}
        if (n.size() == 2 && n[0] == 'R' && rna.count(n[1])) {return n.substr(1);}   // RA, RU5, rA
        if (n.size() == 2 && n[0] == 'D' && dna.count(n[1])) {return n;}             // DA, DG3
        return "";
    }

    CleanResult clean_pdb(const fs::path& in_pdb) {
        static const std::set<std::string> water = {"HOH", "WAT", "SOL", "TIP3", "TIP", "H2O", "DOD"};
        static const std::map<std::string, std::string> ions = {
            {"K+", "K"}, {"NA+", "NA"}, {"CL-", "CL"}, {"CA2", "CA"}, {"CA2+", "CA"}, {"ZN2", "ZN"}, {"ZN2+", "ZN"},
            {"MG2", "MG"}, {"MG2+", "MG"}, {"K", "K"}, {"NA", "NA"}, {"CL", "CL"}, {"CA", "CA"}, {"ZN", "ZN"}, {"MG", "MG"},
            {"LI", "LI"}, {"RB", "RB"}, {"CS", "CS"}
        };
        static const std::map<std::string, std::string> protein = {{"MSE", "MET"}, {"HSD", "HID"}, {"HSE", "HIE"}, {"HSP", "HIP"}};
        static const std::set<std::string> phosphate = {"P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P"};

        CleanResult res;
        std::map<std::string, int> counts;
        std::istringstream in(read_file(in_pdb));
        std::string line, last_chain = "\x01", last_res;
        bool first_na_of_chain = true, in_model = false, model_done = false;
        std::string current_na_res;
        while (std::getline(in, line)) {
            if (line.rfind("MODEL", 0) == 0) {if (in_model) {model_done = true;} in_model = true; continue;}
            if (line.rfind("ENDMDL", 0) == 0) {model_done = true; continue;}
            if (model_done) {continue;}
            if (line.rfind("TER", 0) == 0) {res.pdb += "TER\n"; first_na_of_chain = true; current_na_res.clear(); continue;}
            if (line.rfind("ATOM", 0) != 0 && line.rfind("HETATM", 0) != 0) {continue;}
            if (line.size() < 54) {continue;}
            line.resize(std::max<std::size_t>(line.size(), 80), ' ');

            char alt = line[16];
            if (alt != ' ' && alt != 'A' && alt != '1') {counts["dropped alternate locations"]++; continue;}
            line[16] = ' ';

            std::string resname = upper(trim(line.substr(17, 4)));
            std::string atom = trim(line.substr(12, 4));
            std::string chain = line.substr(21, 1);
            std::string resid = line.substr(22, 5);
            if (chain != last_chain) {first_na_of_chain = true; current_na_res.clear(); last_chain = chain;}

            if (water.count(resname)) {counts["dropped water"]++; continue;}

            std::string newres = resname, newatom = atom;
            if (auto it = protein.find(resname); it != protein.end()) {
                newres = it->second;
                if (resname == "MSE" && atom == "SE") {newatom = "SD"; line.replace(76, 2, " S");}
                counts[resname + " -> " + newres]++;
            } else if (auto ion = ions.find(resname); ion != ions.end()) {
                newres = ion->second; newatom = ion->second;
                if (resname != newres || atom != newatom) {counts["ion " + resname + " -> " + newres]++;}
            } else if (auto nt = nucleotide_name(resname); !nt.empty()) {
                newres = nt;
                if (resname != nt) {counts["nucleotide " + resname + " -> " + nt]++;}
                // amber's 5'-terminal building blocks carry no phosphate
                std::string key = chain + resid;
                if (first_na_of_chain) {current_na_res = key; first_na_of_chain = false;}
                if (key == current_na_res && phosphate.count(atom)) {counts["dropped 5' phosphate"]++; continue;}
            }

            line.replace(0, 6, "ATOM  ");
            line.replace(17, 4, pad_resname(newres));
            line.replace(12, 4, pad_atomname(newatom));
            res.pdb += trim(line.substr(0, 80)) + "\n";
        }
        res.pdb += "END\n";
        for (auto& [k, v] : counts) {res.notes.push_back(k + ": " + std::to_string(v) + " atoms");}
        return res;
    }

    // pdb2gmx does not notice missing residues: it bonds straight across the gap ("Long Bond" in its output), and the
    // stretched bond then silently pulls the two ends together during the run. This ends the chain at every gap
    // instead (a TER record; pdb2gmx's default -chainsep id_or_ter makes each segment its own molecule with termini).
    // Gaps: C(i)-N(i+1) > 2.0 A for amino acids, O3'(i)-P(i+1) > 2.2 A for nucleotides.
    std::string split_at_gaps(const std::string& pdb, int& n_split) {
        static const std::set<std::string> phosphate = {"P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P"};
        struct Res {std::string key, chain; std::vector<std::string> lines; std::map<std::string, std::array<double, 3>> xyz; bool ter_after = false;};
        std::vector<Res> res;
        std::istringstream in(pdb);
        std::string line;
        while (std::getline(in, line)) {
            if (line.rfind("TER", 0) == 0) {if (!res.empty()) {res.back().ter_after = true;} continue;}
            if (line.rfind("ATOM", 0) != 0 || line.size() < 54) {continue;}
            std::string key = line.substr(17, 10);  // resname, chain, resid, insertion code
            if (res.empty() || res.back().key != key || res.back().ter_after) {res.push_back({key, line.substr(21, 1), {}, {}, false});}
            res.back().lines.push_back(line);
            try {res.back().xyz[trim(line.substr(12, 4))] = {std::stod(line.substr(30, 8)), std::stod(line.substr(38, 8)), std::stod(line.substr(46, 8))};} catch (...) {}
        }
        auto dist = [](const std::array<double, 3>& a, const std::array<double, 3>& b) {
            return std::sqrt((a[0]-b[0])*(a[0]-b[0]) + (a[1]-b[1])*(a[1]-b[1]) + (a[2]-b[2])*(a[2]-b[2]));
        };
        std::string out;
        n_split = 0;
        for (std::size_t i = 0; i < res.size(); ++i) {
            bool split = false, nucleotide_start = false;
            if (i > 0 && !res[i-1].ter_after && res[i-1].chain == res[i].chain) {
                auto& a = res[i-1].xyz; auto& b = res[i].xyz;
                if (a.count("C") && b.count("N") && !a.count("O3'")) {split = dist(a.at("C"), b.at("N")) > 2.0;}
                else if (a.count("O3'") && b.count("P")) {split = dist(a.at("O3'"), b.at("P")) > 2.2; nucleotide_start = split;}
            }
            if (split) {out += "TER\n"; ++n_split;}
            for (auto& l : res[i].lines) {
                // a nucleotide that now starts a chain must lose its phosphate like any 5' end
                if (nucleotide_start && phosphate.count(trim(l.substr(12, 4)))) {continue;}
                out += l + "\n";
            }
            if (res[i].ter_after) {out += "TER\n";}
        }
        return out + "END\n";
    }

    std::size_t count_occurrences(const std::string& text, const std::string& what) {
        std::size_t n = 0;
        for (auto p = text.find(what); p != std::string::npos; p = text.find(what, p + what.size())) {++n;}
        return n;
    }

    //##################################//
    //###         SETTINGS           ###//
    //##################################//
    struct Options {
        double production_ns = 20;
        double frame_ps = 2;
        double equilibration_ps = 100;
        double box_extend_nm = 1.5;
        int em_steps = 5000;
        int max_resubmit = 6;
        bool split_gaps = false;
        std::string job_template;
        SystemSettings ss {
            .forcefield = option::Forcefield::AMBER99SB_ILDN,
            .watermodel = option::WaterModel::TIP4P2005,
            .boxtype = option::BoxType::DODECAHEDRON,
            .cation = option::Cation::NA,
            .anion = option::Anion::CL,
            .custom_options = {}
        };
    };

    constexpr double dt_ps = 0.002;
    long long steps(double ps) {return std::llround(ps / dt_ps);}

    // Index groups that work for proteins, nucleic acids and complexes alike. "Protein" and "Backbone" only exist for
    // proteins, so the templates' "Protein Water_and_ions" coupling groups cannot be used here.
    //   Solvent    water and the counter-ions genion added
    //   Solute     everything else, including ions that came with the structure
    //   Restrained protein backbone N CA C, and the P of every nucleotide (the 5' terminal one has none)
    const std::string solvent_sel = "\"Solvent\" resname SOL NA CL";
    const std::string solute_sel = "\"Solute\" not resname SOL NA CL";
    const std::string restrained_sel = "\"Restrained\" not resname SOL NA CL and name N CA C P";

    //##################################//
    //###        JOB SCRIPTS         ###//
    //##################################//
    // The body runs in bash under the template's header, which must define GMX (gmx binary), GMXLIB, NT (OpenMP
    // threads, one GPU) and MAXH (hours per job). Everything here is relative to the part's folder.
    std::string job_body(const fs::path& part, const std::string& eq_extra, const std::string& prod_extra, int max_resubmit) {
        std::ostringstream b;
        b << "set -u\n"
             "cd " << fs::absolute(part).string() << " || exit 1\n"
             "log() { echo \"[$(date '+%F %T')] ${SLURM_JOB_ID:-local} $*\" >> progress.log; }\n"
             "fail() { log \"FAILED in $1\"; { echo \"stage: $1\"; echo \"job: ${SLURM_JOB_ID:-local} on $(hostname)\"; tail -n 40 \"$2\" 2>/dev/null; } > FAILED; exit 1; }\n"
             "[ -f DONE ] && { log 'already done'; exit 0; }\n"
             "[ -f FAILED ] && { log 'FAILED exists; not running'; exit 1; }\n"
             "\n"
             "# One GPU per job, explicit thread count, and a pin offset derived from the GPU index so jobs sharing a\n"
             "# node never pin onto the same cores (Smaug has no CPU cgroups).\n"
             "GPU_IDX=${SLURM_JOB_GPUS:-${CUDA_VISIBLE_DEVICES:-0}}; GPU_IDX=${GPU_IDX%%,*}\n"
             "case $GPU_IDX in ''|*[!0-9]*) GPU_IDX=0;; esac\n"
             "NCPU=$(nproc --all)\n"
             "if [ $(( (GPU_IDX + 1) * NT )) -le $NCPU ]; then PIN=\"-pin on -pinoffset $(( GPU_IDX * NT )) -pinstride 1\"; else PIN=\"-pin auto\"; fi\n"
             "MDRUN=\"$GMX mdrun -ntmpi 1 -ntomp $NT $PIN -maxh $MAXH -stepout 50000\"\n"
             "log \"start on $(hostname) gpu $GPU_IDX: $PIN\"\n"
             "\n"
             "if [ ! -f em/em.gro ]; then\n"
             "    log 'energy minimisation'\n"
             "    ( cd em && $MDRUN -deffnm em > md.lis 2>&1 ) || fail em em/md.lis\n"
             "fi\n"
             "if [ ! -f eq/eq.gro ]; then\n"
             "    if [ ! -f eq/eq.tpr ]; then\n"
             "        ( cd eq && $GMX grompp -f ../mdp/eq.mdp -c ../em/em.gro -p ../setup/topol.top -o eq.tpr " << eq_extra << " > grompp.log 2>&1 ) || fail eq-grompp eq/grompp.log\n"
             "    fi\n"
             "    log 'equilibration'\n"
             "    ( cd eq && $MDRUN -deffnm eq -cpi eq.cpt > md.lis 2>&1 ) || fail eq eq/md.lis\n"
             "fi\n"
             "if [ -f eq/eq.gro ] && [ ! -f prod/prod.gro ]; then\n"
             "    if [ ! -f prod/prod.tpr ]; then\n"
             "        ( cd prod && $GMX grompp -f ../mdp/prod.mdp -c ../eq/eq.gro -t ../eq/eq.cpt -p ../setup/topol.top -o prod.tpr " << prod_extra << " > grompp.log 2>&1 ) || fail prod-grompp prod/grompp.log\n"
             "    fi\n"
             "    log 'production'\n"
             "    ( cd prod && $MDRUN -deffnm prod -cpi prod.cpt >> md.lis 2>&1 ) || fail prod prod/md.lis\n"
             "fi\n"
             "\n"
             "if [ -f prod/prod.gro ]; then log 'done'; touch DONE; exit 0; fi\n"
             "# mdrun stopped at -maxh: continue from the checkpoint in a fresh job\n"
             "N=$(cat resubmits 2>/dev/null || echo 0)\n"
             "if [ \"$N\" -ge " << max_resubmit << " ]; then fail \"resubmission limit (" << max_resubmit << ")\" progress.log; fi\n"
             "echo $((N + 1)) > resubmits\n"
             "if [ -n \"${SLURM_JOB_ID:-}\" ]; then\n"
             "    sbatch job.sh >> progress.log 2>&1 || fail resubmit progress.log\n"
             "    log \"resubmitted ($((N + 1)))\"\n"
             "fi\n";
        return b.str();
    }

    // Fills the template line by line: the body replaces the one line that is exactly $(body), and $(jobname) and
    // $(output) are replaced on #SBATCH lines and commands only. Comments are left alone, so documentation in the
    // template that mentions the placeholders cannot pull the body above the #SBATCH header (sbatch ignores every
    // directive after the first command).
    void write_job(const fs::path& part, const std::string& jobname, const std::string& tmpl, const std::string& body) {
        std::istringstream in(read_file(tmpl));
        std::string line, out;
        int bodies = 0;
        while (std::getline(in, line)) {
            if (trim(line) == "$(body)") {out += body; ++bodies; continue;}
            bool comment = line.rfind("#", 0) == 0 && line.rfind("#SBATCH", 0) != 0;
            if (!comment) {
                for (auto [from, to] : std::vector<std::pair<std::string, std::string>>{{"$(jobname)", jobname}, {"$(output)", fs::absolute(part).string()}}) {
                    for (std::size_t p = line.find(from); p != std::string::npos; p = line.find(from, p + to.size())) {line.replace(p, from.size(), to);}
                }
            }
            out += line + "\n";
        }
        if (bodies != 1) {throw std::runtime_error("job template must have exactly one line that is just $(body): " + tmpl);}
        write_file(part / "job.sh", out);
        fs::permissions(part / "job.sh", fs::perms::owner_exec, fs::perm_options::add);
    }

    std::string read_unit_cell(const fs::path& gro) {
        std::ifstream in(gro);
        std::string line, last;
        while (std::getline(in, line)) {if (!trim(line).empty()) {last = line;}}
        return last;
    }

    std::size_t gro_atoms(const fs::path& gro) {
        std::ifstream in(gro);
        std::string line;
        std::getline(in, line); std::getline(in, line);
        try {return std::stoul(trim(line));} catch (...) {return 0;}
    }

    //##################################//
    //###          PREPARE           ###//
    //##################################//
    struct PartResult {bool ok = false; std::string error; std::size_t atoms = 0; std::size_t long_bonds = 0;};

    PartResult prepare_molecule(const std::string& name, const fs::path& pdb_in, const fs::path& part, const Options& o, std::vector<std::string>& notes) {
        PartResult r;
        fs::path setup = part / "setup", mdp = part / "mdp";
        for (auto d : {setup, mdp, part / "em", part / "eq", part / "prod"}) {fs::create_directories(d);}
        gmx::gmx::set_logfile((part / "output.log").string(), (part / "cmd.log").string());
        auto ff = option::IForcefield::construct(o.ss.forcefield);
        auto wm = option::IWaterModel::construct(o.ss.watermodel);

        GROFile solv_ion((setup / "solv_ion.gro").string());
        TOPFile top((setup / "topol.top").string());
        NDXFile index((setup / "index.ndx").string());
        if (!fs::exists(setup / "solv_ion.gro") || !fs::exists(setup / "topol.top")) {
            auto cleaned = clean_pdb(pdb_in);
            notes.insert(notes.end(), cleaned.notes.begin(), cleaned.notes.end());
            if (o.split_gaps) {
                int n = 0;
                cleaned.pdb = split_at_gaps(cleaned.pdb, n);
                if (n) {notes.push_back("split at " + std::to_string(n) + " gap(s)");}
            }
            write_file(setup / (name + "_clean.pdb"), cleaned.pdb);
            std::size_t log_before = fs::exists(part / "output.log") ? read_file(part / "output.log").size() : 0;

            auto[conf, top_, posre] = pdb2gmx(PDBFile((setup / (name + "_clean.pdb")).string()))
                .output((setup).string())
                .ignore_hydrogens()
                .water_model(wm.get())
                .forcefield(ff.get())
            .run();
            top = top_;

            // bonds pdb2gmx made across missing residues; recorded, and visible in status
            std::size_t long_bonds = count_occurrences(read_file(part / "output.log").substr(log_before), "Long Bond");
            if (long_bonds) {write_file(part / "LONG_BONDS", std::to_string(long_bonds) + " pdb2gmx long-bond warning(s): bonds across missing residues; see output.log\n");}
            else if (fs::exists(part / "LONG_BONDS")) {fs::remove(part / "LONG_BONDS");}

            auto[uc] = editconf(conf)
                .output((setup / "uc.gro").string())
                .box_type(o.ss.boxtype)
                .extend(o.box_extend_nm)
            .run();

            auto[solv] = solvate(uc)
                .output((setup / "solv.gro").string())
                .solvent(ff.get(), wm.get())
                .radius(0.2)
                .topology(top)
            .run();

            MDPFile empty((setup / "empty.mdp").string()); empty.create();
            auto[ions] = grompp(empty, top, solv)
                .output((setup / "ions.tpr").string())
                .warnings(1)
            .run();
            empty.remove();

            genion(ions)
                .output(solv_ion)
                .topology(top)
                .neutralize()
                .cation(o.ss.cation)
                .anion(o.ss.anion)
                .ion_group("SOL")
            .run();
        }

        if (!fs::exists(setup / "index.ndx") || !index.contains("Restrained")) {
            if (fs::exists(setup / "index.ndx")) {fs::remove(setup / "index.ndx");}
            make_ndx(solv_ion).output(index).run();
            for (auto& [file, sel] : std::vector<std::pair<std::string, std::string>>{
                {"solvent.ndx", solvent_sel}, {"solute.ndx", solute_sel}, {"restrained.ndx", restrained_sel}}) {
                auto[tmp] = md::select(solv_ion).output((setup / file).string()).define(sel).run();
                index.append_file(tmp);
                tmp.remove();
            }
        }

        // backbone restraints, split over the per-chain topologies pdb2gmx wrote; active with -DPOSRESBACKBONE
        if (!fs::exists(setup / "backbone.itp")) {
            auto[backbone] = genrestr(solv_ion)
                .output((setup / "backbone.itp").string())
                .index(index)
                .group("Restrained")
                .force(2000, 2000, 2000)
            .run();
            auto chains = backbone.split_restraints(top.get_includes());
            top.include_new_type(chains, "POSRESBACKBONE");
        }

        // mdp files
        auto seed = seed_from_name(name);
        mdp::templates::minimize::base()
            .add(MDPOptions::nsteps = o.em_steps)
            .add(MDPOptions::emtol = 1000.0)
            .add(MDPOptions::emstep = 0.01)
            .write((mdp / "em.mdp").string());
        mdp::templates::equilibrate::mol()
            .add(MDPOptions::nsteps = static_cast<int>(steps(o.equilibration_ps)))
            .add(MDPOptions::tc_grps = "Solute Solvent")
            .add(MDPOptions::gen_temp = 298.15)
            .add(MDPOptions::gen_seed = static_cast<int>(seed))
            .add(MDPOptions::ld_seed = static_cast<int>(seed + 1))
            .write((mdp / "eq.mdp").string());
        mdp::templates::production::mol()
            .add(MDPOptions::nsteps = std::to_string(steps(o.production_ns * 1000)))
            .add(MDPOptions::nstxout_compressed = static_cast<int>(steps(o.frame_ps)))
            .add(MDPOptions::tc_grps = "Solute Solvent")
            .add(MDPOptions::gen_vel = "no")
            .add(MDPOptions::continuation = "yes")
            .add(MDPOptions::ld_seed = static_cast<int>(seed + 2))
            .write((mdp / "prod.mdp").string());

        if (!fs::exists(part / "em" / "em.tpr")) {
            grompp(MDPFile((mdp / "em.mdp").string()), top, solv_ion)
                .output((part / "em" / "em.tpr").string())
                .warnings(1)
            .run();
        }

        std::string idx = "-n ../setup/index.ndx -maxwarn 1";
        write_job(part, "cat_" + name + "_mol", o.job_template, job_body(part,
            "-r ../em/em.gro " + idx, "-r ../eq/eq.gro " + idx, o.max_resubmit));
        r.ok = true;
        r.atoms = gro_atoms(setup / "solv_ion.gro");
        if (fs::exists(part / "LONG_BONDS")) {try {r.long_bonds = std::stoul(read_file(part / "LONG_BONDS"));} catch (...) {r.long_bonds = 1;}}
        return r;
    }

    PartResult prepare_buffer(const std::string& name, const fs::path& mol_part, const fs::path& part, const Options& o) {
        PartResult r;
        fs::path setup = part / "setup", mdp = part / "mdp";
        for (auto d : {setup, mdp, part / "em", part / "eq", part / "prod"}) {fs::create_directories(d);}
        gmx::gmx::set_logfile((part / "output.log").string(), (part / "cmd.log").string());
        auto ff = option::IForcefield::construct(o.ss.forcefield);
        auto wm = option::IWaterModel::construct(o.ss.watermodel);

        GROFile gro((setup / "buffer.gro").string());
        TOPFile top((setup / "topol.top").string());
        if (!fs::exists(setup / "buffer.gro") || !fs::exists(setup / "topol.top")) {
            std::string ff_s = ff->filename() + ".ff", wm_s = wm->filename() + ".itp";
            top.create(
                "; Buffer for " + name + ": the molecule's unit cell filled with water\n"
                "#include \"" + ff_s + "/forcefield.itp\"\n"
                "#include \"" + ff_s + "/" + wm_s + "\"\n"
                "#include \"" + ff_s + "/ions.itp\"\n\n"
                "[ system ]\nBUFFER\n\n"
                "[ molecules ]\n; Compound\n"
            );
            // the same unit cell as the molecule, so the envelope fits and the systems are comparable
            GROFile box((setup / "box.gro").string());
            box.create(" \n0\n" + read_unit_cell(mol_part / "setup" / "solv_ion.gro") + "\n");
            solvate(box)
                .output(gro)
                .solvent(ff.get(), wm.get())
                .topology(top)
            .run();
        }

        auto seed = seed_from_name(name);
        mdp::templates::minimize::base()
            .add(MDPOptions::nsteps = o.em_steps)
            .add(MDPOptions::emtol = 1000.0)
            .add(MDPOptions::emstep = 0.01)
            .write((mdp / "em.mdp").string());
        mdp::templates::equilibrate::solv()
            .add(MDPOptions::nsteps = static_cast<int>(steps(o.equilibration_ps)))
            .add(MDPOptions::gen_temp = 298.15)
            .add(MDPOptions::gen_seed = static_cast<int>(seed + 3))
            .add(MDPOptions::ld_seed = static_cast<int>(seed + 4))
            .write((mdp / "eq.mdp").string());
        mdp::templates::production::solv()
            .add(MDPOptions::nsteps = std::to_string(steps(o.production_ns * 1000)))
            .add(MDPOptions::nstxout_compressed = static_cast<int>(steps(o.frame_ps)))
            .add(MDPOptions::gen_vel = "no")
            .add(MDPOptions::continuation = "yes")
            .add(MDPOptions::ld_seed = static_cast<int>(seed + 5))
            .write((mdp / "prod.mdp").string());

        if (!fs::exists(part / "em" / "em.tpr")) {
            grompp(MDPFile((mdp / "em.mdp").string()), top, gro)
                .output((part / "em" / "em.tpr").string())
                .warnings(1)
            .run();
        }
        write_job(part, "cat_" + name + "_buf", o.job_template, job_body(part, "-maxwarn 1", "-maxwarn 1", o.max_resubmit));
        r.ok = true;
        r.atoms = gro_atoms(setup / "buffer.gro");
        return r;
    }

    int prepare(const fs::path& selected, const fs::path& runs, const std::vector<std::string>& only, const Options& o) {
        if (!fs::exists(o.job_template)) {throw std::runtime_error("job template not found: " + o.job_template);}
        fs::create_directories(runs);
        fs::create_directories("temp/md");  // the gmx wrappers write grompp's -po and scratch index files here
        auto names = system_names(selected, only);
        fs::path report = runs / "setup_report.tsv";
        std::map<std::string, std::string> rows;
        if (fs::exists(report)) {   // keep earlier rows for systems not touched in this call
            std::istringstream in(read_file(report)); std::string line; std::getline(in, line);
            while (std::getline(in, line)) {if (!line.empty()) {rows[line.substr(0, line.find('\t'))] = line;}}
        }

        int n_ok = 0, n_fail = 0, i = 0;
        for (auto& name : names) {
            ++i;
            fs::path pdb = selected / name / (name + ".pdb");
            if (!fs::exists(pdb)) {console::print_warning("skipping " + name + ": no " + pdb.string()); continue;}
            console::print_info("[" + std::to_string(i) + "/" + std::to_string(names.size()) + "] " + name);
            fs::path sys = runs / name;
            fs::create_directories(sys);
            if (fs::exists(sys / "SETUP_FAILED")) {fs::remove(sys / "SETUP_FAILED");}
            std::vector<std::string> notes;
            PartResult mol, buf;
            std::string stage = "molecule";
            try {
                mol = prepare_molecule(name, pdb, sys / "molecule", o, notes);
                stage = "buffer";
                buf = prepare_buffer(name, sys / "molecule", sys / "buffer", o);
            } catch (const std::exception& e) {
                std::string msg = std::string(e.what());
                write_file(sys / "SETUP_FAILED", stage + ": " + msg + "\nsee " + stage + "/output.log\n");
                console::print_warning("  setup failed (" + stage + "): " + msg.substr(0, 300));
                (stage == "molecule" ? mol : buf).error = msg;
            }
            std::string joined;
            for (auto& n : notes) {joined += (joined.empty() ? "" : "; ") + n;}
            if (!notes.empty()) {console::print_text("  cleaned: " + joined);}
            write_file(sys / "cleaning_notes.txt", joined + "\n");
            bool ok = mol.ok && buf.ok;
            ok ? ++n_ok : ++n_fail;
            std::string err = mol.error.empty() ? buf.error : mol.error;
            std::replace(err.begin(), err.end(), '\t', ' '); std::replace(err.begin(), err.end(), '\n', ' ');
            if (mol.long_bonds) {console::print_warning("  " + std::to_string(mol.long_bonds) + " pdb2gmx long-bond warning(s): bonds across missing residues (--split-gaps ends the chain there instead)");}
            rows[name] = name + "\t" + (ok ? "ok" : "failed") + "\t" + std::to_string(mol.atoms) + "\t" + std::to_string(buf.atoms)
                + "\t" + std::to_string(mol.long_bonds)
                + "\t" + std::to_string(seed_from_name(name)) + "\t" + joined + "\t" + err.substr(0, 400);
        }
        std::string out = "system\tsetup\tmolecule_atoms\tbuffer_atoms\tlong_bond_warnings\tseed\tcleaning\terror\n";
        for (auto& [k, v] : rows) {out += v + "\n";}
        write_file(report, out);
        console::print_info("\nprepared " + std::to_string(n_ok) + ", failed " + std::to_string(n_fail) + "; report in " + report.string());
        return n_fail == 0 ? 0 : 2;
    }

    //##################################//
    //###       SUBMIT / STATUS      ###//
    //##################################//
    struct QueueEntry {std::string state, node;};
    std::map<std::string, QueueEntry> queue() {
        std::map<std::string, QueueEntry> q;
        FILE* p = popen("squeue -h -u \"$USER\" -o '%j %T %N' 2>/dev/null", "r");
        if (!p) {return q;}
        char buf[512];
        while (fgets(buf, sizeof buf, p)) {
            std::istringstream ss(buf); std::string j, s, n; ss >> j >> s >> n;
            if (!j.empty()) {q[j] = {s, n};}
        }
        pclose(p);
        return q;
    }

    // sbatch stops reading #SBATCH directives at the first command, so a directive after one is silently ignored
    // (no GPU, default time limit, ...). Refuse to submit such a script.
    bool sbatch_header_ok(const fs::path& job, std::string& why) {
        std::istringstream in(read_file(job));
        std::string line;
        bool command_seen = false;
        int n = 0, directives = 0;
        while (std::getline(in, line)) {
            ++n;
            std::string t = trim(line);
            if (t.rfind("#SBATCH", 0) == 0) {
                ++directives;
                if (command_seen) {why = "#SBATCH on line " + std::to_string(n) + " comes after a command"; return false;}
            } else if (!t.empty() && t[0] != '#') {command_seen = true;}
        }
        if (directives == 0) {why = "no #SBATCH directives"; return false;}
        return true;
    }

    int submit(const fs::path& runs, const std::vector<std::string>& only, bool go) {
        auto q = queue();
        int n = 0;
        for (auto& name : system_names(runs, only)) {
            fs::path sys = runs / name;
            if (fs::exists(sys / "SETUP_FAILED")) {console::print_text(name + ": setup failed, skipped"); continue;}
            for (auto [part, tag] : std::vector<std::pair<std::string, std::string>>{{"molecule", "mol"}, {"buffer", "buf"}}) {
                fs::path dir = sys / part;
                std::string job = "cat_" + name + "_" + tag;
                if (!fs::exists(dir / "job.sh")) {continue;}
                if (fs::exists(dir / "DONE") || fs::exists(dir / "FAILED")) {continue;}
                if (q.count(job)) {continue;}
                if (std::string why; !sbatch_header_ok(dir / "job.sh", why)) {
                    console::print_warning(job + ": not submitted, " + why + "; re-run prepare to rewrite job.sh");
                    continue;
                }
                ++n;
                if (!go) {std::cout << "would submit " << (dir / "job.sh").string() << "\n"; continue;}
                std::string cmd = "cd '" + fs::absolute(dir).string() + "' && sbatch job.sh";
                int rc = std::system(cmd.c_str());
                if (rc != 0) {console::print_warning("sbatch failed for " + job);}
            }
        }
        std::cout << (go ? "submitted " : "dry run: ") << n << " job(s)" << (go ? "" : "; add --go to submit") << std::endl;
        return 0;
    }

    struct LogState {double t_ps = 0; double rate = -1; std::time_t start = 0;};
    // Last time stamp in a GROMACS log, and the ns/day of the current job segment estimated from the
    // "Started mdrun" line, the first time stamp after it and the log's modification time.
    LogState parse_log(const fs::path& log) {
        LogState s;
        std::ifstream in(log);
        if (!in) {return s;}
        std::string line, prev;
        double seg_t0 = -1;
        bool want_values = false;
        while (std::getline(in, line)) {
            if (line.find("Started mdrun on rank 0") != std::string::npos) {
                std::tm tm{};
                std::istringstream ds(line.substr(line.find("rank 0") + 7));
                ds >> std::get_time(&tm, "%a %b %d %H:%M:%S %Y");
                if (!ds.fail()) {tm.tm_isdst = -1; s.start = std::mktime(&tm);}
                seg_t0 = -1;
            }
            if (want_values) {
                std::istringstream vs(line); double step, t;
                if (vs >> step >> t) {s.t_ps = t; if (seg_t0 < 0) {seg_t0 = t;}}
                want_values = false;
            }
            if (line.find("Step") != std::string::npos && line.find("Time") != std::string::npos) {want_values = true;}
        }
        if (s.start > 0 && seg_t0 >= 0) {
            auto mtime = fs::last_write_time(log);
            auto sys_mtime = std::chrono::time_point_cast<std::chrono::seconds>(
                mtime - fs::file_time_type::clock::now() + std::chrono::system_clock::now());
            double elapsed = std::difftime(std::chrono::system_clock::to_time_t(sys_mtime), s.start);
            if (elapsed > 60) {s.rate = (s.t_ps - seg_t0) / 1000.0 / (elapsed / 86400.0);}
        }
        return s;
    }

    int status(const fs::path& runs, const std::vector<std::string>& only, double slow_ns_day, double stale_min) {
        auto q = queue();
        std::map<std::string, int> counts;
        std::ostringstream tsv;
        tsv << "system\tpart\tstage\tprod_ns\ttarget_ns\tpercent\tns_per_day\tminutes_since_update\tqueue\tnode\tresubmits\tflag\tdetail\n";
        std::vector<std::string> flagged;
        auto now = std::chrono::system_clock::now();
        for (auto& name : system_names(runs, only)) {
            fs::path sys = runs / name;
            if (fs::exists(sys / "SETUP_FAILED")) {
                auto d = read_file(sys / "SETUP_FAILED"); d = d.substr(0, d.find('\n'));
                tsv << name << "\t-\tsetup_failed\t\t\t\t\t\t\t\t\tFAILED\t" << d << "\n";
                counts["setup failed"]++; flagged.push_back(name + " setup: " + d.substr(0, 150));
                continue;
            }
            for (auto [part, tag] : std::vector<std::pair<std::string, std::string>>{{"molecule", "mol"}, {"buffer", "buf"}}) {
                fs::path dir = sys / part;
                if (!fs::exists(dir / "job.sh")) {continue;}
                std::string job = "cat_" + name + "_" + tag;
                std::string qs = q.count(job) ? q[job].state : "", node = q.count(job) ? q[job].node : "";
                double target = 0;
                {   // target from the production mdp
                    std::istringstream in(read_file(dir / "mdp" / "prod.mdp")); std::string l;
                    while (std::getline(in, l)) {if (l.rfind("nsteps", 0) == 0) {target = std::stod(l.substr(l.find('=') + 1)) * dt_ps / 1000;}}
                }
                std::string stage, flag, detail;
                LogState ls;
                double minutes = -1;
                if (fs::exists(dir / "DONE")) {stage = "done";}
                else if (fs::exists(dir / "FAILED")) {
                    stage = "failed"; flag = "FAILED";
                    auto d = read_file(dir / "FAILED"); detail = d.substr(0, d.find('\n'));
                } else if (fs::exists(dir / "prod" / "prod.tpr")) {stage = "production";}
                else if (fs::exists(dir / "eq" / "eq.tpr")) {stage = "equilibration";}
                else if (fs::exists(dir / "em" / "em.log")) {stage = "minimisation";}
                else {stage = "prepared";}
                if (fs::exists(dir / "prod" / "prod.log")) {
                    ls = parse_log(dir / "prod" / "prod.log");
                    auto mt = fs::last_write_time(dir / "prod" / "prod.log");
                    auto sys_mt = std::chrono::time_point_cast<std::chrono::seconds>(mt - fs::file_time_type::clock::now() + now);
                    minutes = std::chrono::duration<double>(now - sys_mt).count() / 60.0;
                }
                if (stage == "production" && qs == "RUNNING") {
                    if (minutes > stale_min) {flag = "STALE"; detail = "log not updated for " + fmt(minutes, 0) + " min";}
                    else if (ls.rate >= 0 && ls.rate < slow_ns_day) {flag = "SLOW"; detail = fmt(ls.rate, 1) + " ns/day on " + node;}
                }
                if ((stage == "production" || stage == "equilibration" || stage == "minimisation") && qs.empty() && flag.empty()) {
                    flag = "NOT_QUEUED"; detail = "unfinished, not in the queue, no FAILED: resubmit with 'catalogue submit'";
                }
                if (flag.empty() && fs::exists(dir / "LONG_BONDS")) {flag = "LONG_BOND"; detail = trim(read_file(dir / "LONG_BONDS"));}
                std::string resub = fs::exists(dir / "resubmits") ? trim(read_file(dir / "resubmits")) : "0";
                double ns = ls.t_ps / 1000;
                tsv << name << "\t" << part << "\t" << stage << "\t" << fmt(ns, 2) << "\t" << fmt(target, 2) << "\t"
                    << fmt(target > 0 ? 100 * ns / target : 0, 0) << "\t" << (ls.rate >= 0 ? fmt(ls.rate, 1) : "") << "\t"
                    << (minutes >= 0 ? fmt(minutes, 0) : "") << "\t" << qs << "\t" << node << "\t" << resub << "\t" << flag << "\t" << detail << "\n";
                counts[part + " " + stage]++;
                if (!flag.empty()) {flagged.push_back(name + " " + part + " " + flag + ": " + detail);}
            }
        }
        write_file(runs / "status.tsv", tsv.str());
        for (auto& [k, v] : counts) {std::cout << std::setw(5) << v << "  " << k << "\n";}
        if (!flagged.empty()) {
            std::cout << "\nneeds attention (" << flagged.size() << "):\n";
            for (auto& f : flagged) {std::cout << "  " << f << "\n";}
        }
        std::cout << "\nfull table: " << (runs / "status.tsv").string() << std::endl;
        return 0;
    }
}

int main(int argc, char const *argv[]) {
    CLI::App app{"Hydration-shell MD catalogue: prepare, submit and monitor restrained molecule + buffer runs."};
    app.require_subcommand(1);
    io::ExistingFile s_settings;
    auto* p_settings = app.add_option("-s,--settings", s_settings, "Path to the settings file (gmx_exe, gmx_top_path).")->check(CLI::ExistingFile);
    std::vector<std::string> only;
    app.add_option("--only", only, "Restrict to these system names.");

    Options o;
    std::string selected, runs;
    auto* p = app.add_subcommand("prepare", "Set up every system on the frontend. Submits nothing.");
    p->add_option("selected", selected, "Folder with <name>/<name>.pdb per system.")->required()->check(CLI::ExistingDirectory);
    p->add_option("-o,--output", runs, "Run folder.")->required();
    p->add_option("--template", o.job_template, "Job script template with $(jobname), $(output) and $(body).")->required()->check(CLI::ExistingFile);
    p->add_option("--ns", o.production_ns, "Production length in ns.")->capture_default_str();
    p->add_option("--frame-ps", o.frame_ps, "Interval between saved frames in ps.")->capture_default_str();
    p->add_option("--eq-ps", o.equilibration_ps, "Equilibration length in ps.")->capture_default_str();
    p->add_option("--box-extend", o.box_extend_nm, "Distance from the solute to the box edge in nm.")->capture_default_str();
    p->add_flag("--split-gaps", o.split_gaps, "End the chain at missing residues instead of letting pdb2gmx bond across the gap. Applies to systems whose setup has not run yet.");
    p->add_option("--max-resubmit", o.max_resubmit, "Resubmissions a job may make after hitting the wall-time limit.")->capture_default_str();

    std::string runs_s;
    bool go = false;
    auto* s = app.add_subcommand("submit", "Submit prepared jobs that are not queued, done or failed. Dry run unless --go.");
    s->add_option("runs", runs_s, "Run folder.")->required()->check(CLI::ExistingDirectory);
    s->add_flag("--go", go, "Actually call sbatch.");

    std::string runs_t;
    double slow = 100, stale = 60;
    auto* t = app.add_subcommand("status", "Progress, rates and failures; writes <runs>/status.tsv.");
    t->add_option("runs", runs_t, "Run folder.")->required()->check(CLI::ExistingDirectory);
    t->add_option("--slow", slow, "Flag running jobs below this many ns/day.")->capture_default_str();
    t->add_option("--stale", stale, "Flag running jobs whose log is older than this many minutes.")->capture_default_str();
    CLI11_PARSE(app, argc, argv);

    if (p_settings->count() != 0) {settings::read(s_settings);}
    else {settings::discover({"."});}

    try {
        if (*p) {
            if (!gmx().valid_executable()) {throw except::io_error("Invalid GROMACS path \"" + settings::md::gmx_path + "\"");}
            return prepare(selected, runs, only, o);
        }
        if (*s) {return submit(runs_s, only, go);}
        if (*t) {return status(runs_t, only, slow, stale);}
    } catch (const std::exception& e) {
        console::print_critical(e.what());
        return 1;
    }
    return 0;
}
