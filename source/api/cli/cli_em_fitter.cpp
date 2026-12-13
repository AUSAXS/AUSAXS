// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <api/cli/cli_em_fitter.h>

#include <api/cli/detail/CLICommon.h>
#include <constants/ValidFileExtensions.h>
#include <data/Molecule.h>
#include <dataset/Dataset.h>
#include <em/ImageStack.h>
#include <em/detail/EMFitResult.h>
#include <fitter/FitReporter.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <io/Folder.h>
#include <plots/PlotDataset.h>
#include <plots/PlotDistance.h>
#include <plots/PlotProfiles.h>
#include <settings/All.h>
#include <utility/Console.h>
#include <utility/Exceptions.h>

#include <CLI/CLI.hpp>

#include <cmath>
#include <fstream>
#include <string>

using namespace ausaxs;

namespace {
    // two columns of a landscape [level | chi2/dof | mass], for plotting
    Dataset columns(const Dataset& landscape, int x, int y) {
        return Dataset{landscape.col(x), landscape.col(y)};
    }

    void plot_landscapes(const fitter::EMFitResult& fit, const io::Folder& folder) {
        const auto& info = fit.em_info;
        std::string ext = "." + settings::plots::format;

        // the scan near its minimum, where the y-range shows the variation best
        double limit = 5*info.evaluated.find_minimum(1)[1];
        Dataset limited(0, 3);
        for (int i = 0; i < info.evaluated.size_rows(); ++i) {
            if (info.evaluated.index(i, 1) < limit) {limited.push_back({info.evaluated.index(i, 0), info.evaluated.index(i, 1), info.evaluated.index(i, 2)});}
        }

        auto plot_limited = [&] (int x, const std::string& xlabel, const std::string& name) {
            plots::PlotDataset(columns(info.smoothed, x, 1), plots::PlotOptions(style::draw::line, {{"color", style::color::red}, {"xlabel", xlabel}, {"ylabel", "$\\chi_r^2$"}}))
                .plot(columns(limited, x, 1), plots::PlotOptions(style::draw::points, {}))
                .plot(columns(info.minima, x, 1), plots::PlotOptions(style::draw::points, {{"color", style::color::blue}, {"s", 12}}))
            .save(folder + name + ext);
        };
        plot_limited(0, "cutoff [$\\sigma$]", "chi2_evaluated_points_limited");
        if (settings::em::mass_axis) {plot_limited(2, "mass [kDa]", "chi2_evaluated_points_limited_mass");}

        plots::PlotDataset::quick_plot(
            columns(info.evaluated, 0, 1),
            plots::PlotOptions(style::draw::points, {{"xlabel", "cutoff [$\\sigma$]"}, {"ylabel", "$\\chi_r^2$"}}), 
            folder + "chi2_evaluated_points_full" + ext
        );

        if (settings::general::supplementary_plots) {
            plots::PlotDataset::quick_plot(
                columns(info.evaluated, 0, 2), 
                plots::PlotOptions(style::draw::points, {{"xlabel", "cutoff [$\\sigma$]"}, {"ylabel", "mass [kDa]"}, {"title", "Mass as a function of cutoff"}}), 
                folder + "mass" + ext
            );
            if (info.water_factors.size_rows() != 0) {
                plots::PlotDataset::quick_plot(
                    info.water_factors,
                    plots::PlotOptions(style::draw::points, {{"xlabel", "Iteration"}, {"ylabel", "Scaling factor"}}),
                    folder + "water_factors" + ext
                );
            }
        }

        // the cutoffs sampled around the minimum, with their mean and standard deviation
        if (info.near_minimum.size_rows() == 0) {return;}
        double mu = info.near_minimum.mean(1);
        double sigma = info.near_minimum.std(1);
        auto plot_near_minimum = [&] (int x, const std::string& xlabel, const std::string& name) {
            Dataset optimum(0, 2);
            optimum.push_back({x == 0 ? fit.level : fit.mass, fit.fval/fit.dof});
            plots::PlotDataset(columns(info.near_minimum, x, 1), plots::PlotOptions(style::draw::points, {{"xlabel", xlabel}, {"ylabel", "$\\chi_r^2$"}}))
                .hline(mu, plots::PlotOptions(style::draw::line, {{"color", style::color::red}}))
                .hline(mu+sigma, plots::PlotOptions(style::draw::line, {{"color", style::color::red}, {"linestyle", "--"}}))
                .hline(mu-sigma, plots::PlotOptions(style::draw::line, {{"color", style::color::red}, {"linestyle", "--"}}))
                .plot(optimum, plots::PlotOptions(style::draw::points, {{"color", style::color::blue}, {"s", 9}}))
            .save(folder + name + ext);
        };
        plot_near_minimum(0, "cutoff [$\\sigma$]", "chi2_near_minimum");
        if (settings::em::mass_axis) {plot_near_minimum(2, "mass [kDa]", "chi2_near_minimum_mass");}
    }

    // the dummy structure of the optimum, and of the other minima of the scan
    void save_models(em::ImageStack& map, const fitter::EMFitResult& fit, const io::Folder& folder) {
        map.get_protein(map.from_level(fit.level))->save(folder + "model.pdb");

        const auto& minima = fit.em_info.minima;
        std::string info;
        int enumerate = 0;
        for (int i = 0; i < minima.size_rows(); ++i) {
            double level = minima.index(i, 0);
            if (std::abs(level - fit.level) < 0.5) {continue;}
            map.get_protein(map.from_level(level))->save(folder + "models/model_" + std::to_string(++enumerate) + ".pdb");
            info += "Model " + std::to_string(enumerate) + ": (σ, χ²/dof) = " + std::to_string(level) + " " + std::to_string(minima.index(i, 1)) + "\n";
            info += "  Estimated mass = " + std::to_string(minima.index(i, 2)) + " kDa\n";
        }
        if (enumerate != 0) {std::ofstream(folder + "models/info.txt") << info;}
    }
}

int cli_em_fitter(int argc, char const *argv[]) {
    settings::fit::verbose = true;
    settings::general::supplementary_plots = false;
    io::ExistingFile mfile, mapfile;
    cli::ConfigOptions config;
    CLI::App app{"Fit an EM map to a SAXS measurement."};
    auto* input_map = app.add_option("input-map", mapfile, "Path to the EM map.")->check(CLI::ExistingFile);
    auto* input_saxs = app.add_option("input-saxs", mfile, "Path to the SAXS measurement.")->check(CLI::ExistingFile);
    cli::add_general_options(app, "output/em/");
    cli::add_config_subcommand(app, config, "em");
    cli::add_data_subcommand(app, "SAXS")->alias("saxs"); // "saxs" kept for backwards compatibility

    // em subcommands
    auto* sub_em = app.add_subcommand("em", "See and set additional options for the EM map.");
    auto* levelmin = sub_em->add_option("--levelmin,--level", settings::em::alpha_levels.value.min, "Lower limit on the alpha levels to use for the EM map. Note that lowering this limit severely impacts the performance and memory load.");
    auto* levelmax = sub_em->add_option("--levelmax", settings::em::alpha_levels.value.max, "Upper limit on the alpha levels to use for the EM map. Increasing this limit improves the performance.");
    sub_em->add_option("--charge-levels", settings::em::charge_levels.value, "Number of charge levels to use for the EM map.");
    sub_em->add_option("--frequency", settings::em::sample_frequency.value, "Sampling frequency of the EM map.");
    sub_em->add_flag("--hydrate,!--no-hydrate", settings::em::hydrate.value, "Generate a hydration shell for the protein before fitting.");
    sub_em->add_flag("--fixed-weight,!--dynamic-weight", settings::em::fixed_weights.value, "Use a fixed weight for the fit.");

    // fit subcommands
    auto* sub_fit = app.add_subcommand("fit", "See and set additional options for the fitting process.");
    sub_fit->add_option("--max-iterations", settings::fit::max_iterations.value, "Maximum number of iterations to perform. This is only approximate.");
    sub_fit->add_flag("--verbose,!--quiet", settings::fit::verbose.value, "Print the progress of the fit to the console.");

    app.final_callback([&] () {
        if (config.save) {return;} // cli::parse saves the settings, and the program exits afterwards if any input is missing

        // required args (not marked ->required() since that interferes with the help flag for subcommands)
        if (!input_map->count()) {
            console::print_warning("Error: An input EM map is required.");
            throw CLI::RuntimeError(1);
        }
        // the SAXS measurement is optional: if omitted, a raw profile is computed at the cutoff given by 'em --level'
        if (!input_saxs->count() && !levelmin->count()) {
            console::print_warning("Error: Provide either a SAXS measurement to fit against, or 'em --level <σ>' to output a raw scattering profile.");
            throw CLI::RuntimeError(1);
        }
    });

    //###################//
    //### PARSE INPUT ###//
    //###################//
    try {
        if (auto code = cli::parse(app, argc, argv, config, [&] () {return mfile.directory();})) {return *code;}
        if (config.save && (input_map->count() == 0 || input_saxs->count() == 0)) {return 0;}

        bool simulate = input_saxs->count() == 0u; // no SAXS measurement -> output a raw profile instead of fitting

        // validate input
        if (!constants::filetypes::em_map.check(mapfile)) {
            if (!simulate && constants::filetypes::em_map.check(mfile)) {
                std::swap(mapfile, mfile);
            } else {
                throw except::invalid_argument("Unknown EM extensions: \"" + mapfile.str() + "\" and \"" + mfile.str() + "\"");
            }
        }
        if (!simulate && !constants::filetypes::saxs_data.check(mfile)) {
            throw except::invalid_argument("Unknown SAXS data extension: \"" + mfile.str() + "\"");
        }
        if (!settings::em::hydrate) {settings::fit::fit_hydration = false;}

        // simulation mode: compute and save the raw scattering profile at the requested cutoff level
        if (simulate) {
            console::print_info("\nSimulation mode enabled.");
            console::print_text("Please note that the evaluated hydration shell contribution will be quite poor for most molecules in this mode. For more information, refer to the documentation.");
            if ((levelmax->count() != 0u) && settings::em::alpha_levels->min != settings::em::alpha_levels->max) {console::print_warning("Warning: Ignoring --levelmax in simulation mode.");}
            settings::general::output += "simulated/" + mapfile.stem() + "/";
            console::print_text("Simulating scattering profile for map \"" + mapfile.str() + "\" at cutoff level " + std::to_string(settings::em::alpha_levels->min) + "σ");

            em::ImageStack map(mapfile);
            auto* mol = map.get_protein(map.from_level(settings::em::alpha_levels->min));
            if (settings::em::hydrate) {mol->generate_new_hydration();}
            auto hist = mol->get_histogram();

            hist->debye_transform().as_dataset().save(
                settings::general::output + mapfile.stem() + ".dat",
                "q I(q) (raw profile at cutoff level " + std::to_string(settings::em::alpha_levels->min) + " sigma)"
            );
            plots::PlotDistance::quick_plot(hist.get(), settings::general::output + "p(r)." + settings::plots::format);
            plots::PlotProfiles::quick_plot(hist.get(), settings::general::output + "profiles." + settings::plots::format);
            return 0;
        }

        settings::general::output += mfile.stem() + "/" + mapfile.stem() + "/";

        console::print_text("Performing EM fit with map \"" + mapfile.str() + "\" and measurement \"" + mfile.str() + "\"");
        em::ImageStack map(mapfile);
        auto res = map.fit(mfile);

        if (settings::general::generate_plots) {plot_landscapes(*res, settings::general::output);}
        if (settings::em::save_pdb) {save_models(map, *res, settings::general::output);}
        fitter::FitReporter::report(res.get());
        fitter::FitReporter::save(res.get(), {settings::general::output + "report.txt"}, argc, argv);
        res->curves.select_columns({0, 1, 2, 3}).save(
            settings::general::output + "ausaxs.fit",
            "chi2=" + std::to_string(res->fval/res->dof) + " dof=" + std::to_string(res->dof)
        );
    } catch (const except::base&) {
        return 1; // our own exceptions already report themselves when thrown
    } catch (const std::exception& e) {
        console::print_warning(e.what());
        return 1;
    }
    return 0;
}