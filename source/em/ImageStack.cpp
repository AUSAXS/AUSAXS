// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <em/ImageStack.h>

#include <data/Molecule.h>
#include <dataset/PointSet.h>
#include <dataset/SimpleDataset.h>
#include <em/detail/ExtendedLandscape.h>
#include <em/manager/ProteinManager.h>
#include <fitter/SmartFitter.h>
#include <hist/scattering_model/IScatteringModel.h>  // IWYU pragma: keep
#include <hydrate/generation/RadialHydration.h>
#include <math/PeakFinder.h>
#include <math/Vector3.h>
#include <mini/Golden.h>
#include <mini/LimitedScan.h>
#include <mini/MinimumExplorer.h>
#include <mini/detail/Parameter.h>
#include <plots/PlotLandscape.h>
#include <settings/All.h>
#include <settings/EMSettings.h>
#include <utility/Console.h>
#include <utility/Exceptions.h>
#include <utility/Limit.h>
#include <utility/Logging.h>

#include <cassert>
#include <map>

using namespace ausaxs;
using namespace ausaxs::em;
using namespace ausaxs::fitter;

namespace {
    // the (x, y) point with the smallest y-value of a landscape
    Point2D landscape_minimum(const Dataset& landscape) {
        auto min = landscape.find_minimum(1);
        return {min[0], min[1]};
    }
}

ImageStack::ImageStack(const io::ExistingFile& file) : ImageStackBase(file) {
    logging::log("ImageStack created from file \"" + file.str() + "\"");
}

ImageStack::ImageStack(const std::vector<Image>& images) : ImageStackBase(images) {
    logging::log("ImageStack created from " + std::to_string(images.size()) + " images");
}

ImageStack::~ImageStack() = default;

double ImageStack::get_mass(double cutoff) const {
    auto* p = get_protein_manager()->get_protein(cutoff);
    p->clear_grid();
    return p->get_excluded_volume_mass()/1e3;
}

std::unique_ptr<EMFitResult> ImageStack::fit(const io::ExistingFile& file) {
    Limit lim = {from_level(settings::em::alpha_levels->min), from_level(settings::em::alpha_levels->max)};
    mini::Parameter param("cutoff", lim.center(), lim);
    return fit(file, param);
}

std::unique_ptr<EMFitResult> ImageStack::fit(const io::ExistingFile& file, mini::Parameter& param) {
    if (!param.bounds.has_value()) {return fit(file);} // ensure parameter bounds are present
    logging::log("ImageStack: Preparing fit to file \"" + file.str() + "\"");
    SimpleDataset data(file);
    if (settings::axes::rebin) {data.rebin();}
    return fit(data, param);
}

std::unique_ptr<EMFitResult> ImageStack::fit(const SimpleDataset& data, mini::Parameter& param) {
    assert(param.bounds.has_value() && "ImageStack::fit: The cutoff parameter must be bounded.");
    logging::log("ImageStack: Preparing fit with cutoff bounds [" + std::to_string(param.bounds->min) + ", " + std::to_string(param.bounds->max) + "]");
    return fit_helper(std::make_shared<SmartFitter>(data), param);
}

namespace {
    std::shared_ptr<FitResult> last_fit; //? not the prettiest option, but it works for now
}

std::function<std::vector<double>(const std::vector<double>&)> ImageStack::prepare_function(std::shared_ptr<SmartFitter> _fitter) {
    // convert the calculated intensities to absolute scale
    // utility::print_warning("Warning in ImageStack::prepare_function: Not using absolute scale.");
    // auto protein = phm->get_protein(1);
    // double c = settings::em::concentration;                                // concentration
    // double m = protein->get_absolute_mass()*constants::unit::external::mg;          // mass
    // double DrhoV2 = std::pow(protein->get_relative_charge(), 2);          // charge
    // double re2 = pow(constants::radius::electron*constants::unit::external::cm, 2); // squared scattering length
    // double I0 = DrhoV2*re2*c/m;
    // fitter.normalize_intensity(I0);

    // stored vars for optimization
    static double last_c;
    static int counter;
    last_c = 5;
    counter = 0;

    // fitter is captured by value to guarantee its lifetime will be the same as the lambda
    // 'this' is ok since prepare_function is private and thus only used within the class itself
    hydrate::RadialHydration::set_noise_generator([] () {return Vector3<double>{0, 0, 0};}); // ensure hydration shell is deterministic
    return [this, fitter = std::move(_fitter)] (const std::vector<double>& params) -> std::vector<double> {
        if (settings::em::hydrate) {
            // pointer cast is ok since the type should always be HydrationFitter when hydration is enabled
            fitter->set_guess({mini::Parameter{constants::fit::to_string(constants::fit::Parameters::SCALING_WATER), last_c, {0, 200}}});
            fitter->set_algorithm(mini::algorithm::SCAN);
            fitter->set_model(get_protein_manager()->get_histogram(params[0]));

            auto mass = get_protein_manager()->get_excluded_volume_mass()/1e3;                                                // mass in kDa
            last_fit = fitter->fit();                                                                     // do the fit
            water_factors.push_back(last_fit->get_parameter(constants::fit::Parameters::SCALING_WATER));  // record c value
            last_c = last_fit->get_parameter(constants::fit::Parameters::SCALING_WATER).value;            // update c for next iteration
            evals.emplace_back(params[0], mass, get_protein_manager()->get_volume_grid(), std::move(last_fit->evaluated_points));  // record evaluated points
        } else {
            fitter->set_model(get_protein_manager()->get_histogram(params[0]));
            auto mass = get_protein_manager()->get_excluded_volume_mass()/1e3;      // mass in kDa
            last_fit = fitter->fit();
            evals.emplace_back(params[0], mass, get_protein_manager()->get_volume_grid(), std::move(last_fit->evaluated_points));  // record evaluated points
        }

        double val = last_fit->fval;
        progress.notify(counter++);
        if (settings::fit::verbose) {
            console::print_text_minor("Step " + std::to_string(counter) + ": Evaluated cutoff value " + std::to_string(params[0]) + " with chi2 " + std::to_string(val));
        }
        return last_fit->curves.col("residuals");
    }; 
}

std::unique_ptr<EMFitResult> ImageStack::fit_helper(const std::shared_ptr<SmartFitter>& fitter, mini::Parameter& param) {
    assert(param.bounds.has_value() && "ImageStack::fit_helper: The cutoff parameter must be bounded. Both fit() overloads guarantee this before calling.");
    //##########################################################//
    //###                       SETUP                        ###//
    //##########################################################//
    if (settings::em::plot_landscapes && settings::em::hydrate) {
        fitter->set_algorithm(mini::algorithm::SCAN);
    }

    if (param.bounds->max <= param.bounds->min) {
        throw except::invalid_argument(
            "ImageStack::fit: The lower level " + std::to_string(to_level(param.bounds->min)) + " must be below the upper level " + std::to_string(to_level(param.bounds->max)) + "."
        );
    }

    evals.clear();
    water_factors.clear();
    update_charge_levels(*param.bounds);
    set_minimum_bounds(param.bounds->min);
    auto func = prepare_function(fitter);
    auto within_levels = [levels = *param.bounds] (Limit l) {return Limit(std::max(l.min, levels.min), std::min(l.max, levels.max));};
    mini::Landscape scanned; // since we'll be using multiple minimizers, we'll need to store the evaluated points manually
    int dof = fitter->dof()-1; // minus one because we're also fitting the cutoff
    double mass_max = get_mass(param.bounds->max);
    if (mass_max == 0) { // an empty model leaves the fit nothing to scale
        throw except::invalid_argument(
            "ImageStack::fit: The map has no voxels above the upper level " + std::to_string(to_level(param.bounds->max)) + ". Lower the upper level."
        );
    }
    console::print_text("The mass range [" + std::to_string(get_mass(param.bounds->min)) + ", " + std::to_string(mass_max) + "] kDa will be scanned.");

    // [cutoff | mass] of every cutoff evaluated so far
    auto mass_table = [this] () {
        std::map<double, double> masses;
        for (const auto& eval : evals) {masses[eval.cutoff] = eval.mass;}
        Dataset table(static_cast<int>(masses.size()), 2);
        int i = 0;
        for (auto [cutoff, mass] : masses) {
            table.index(i, 0) = cutoff;
            table.index(i++, 1) = mass;
        }
        return table;
    };

    // [level | chi2/dof | mass] of the given cutoffs, sorted by level
    auto as_landscape = [this, dof] (const std::vector<double>& cutoffs, const std::vector<double>& chi2, const Dataset& masses) {
        auto mass = masses.interpolate(cutoffs);
        Dataset landscape(static_cast<int>(cutoffs.size()), 3);
        for (int i = 0; i < static_cast<int>(cutoffs.size()); ++i) {
            landscape.index(i, 0) = to_level(cutoffs[i]);
            landscape.index(i, 1) = chi2[i]/dof;
            landscape.index(i, 2) = mass.index(i, 1);
        }
        landscape.sort(0);
        return landscape;
    };

    EMFitResult::EMFitInfo info;

    //##########################################################//
    //###                DETERMINE LANDSCAPE                 ###//
    //##########################################################//
    mini::LimitedScan minimizer(func, param, settings::fit::max_iterations);
    minimizer.set_limit(5, true);
    Dataset chi2_data;
    {
        logging::log("ImageStack: running scan with " + std::to_string(settings::fit::max_iterations) + " iterations");
        auto l = minimizer.landscape(settings::fit::max_iterations);
        scanned.append(l);
        chi2_data = l.as_dataset();
    }

    chi2_data.sort(0);
    auto min_abs = landscape_minimum(chi2_data);
    console::print_text_minor("Minimum at " + std::to_string(min_abs.x) + " with chi2 " + std::to_string(min_abs.y));

    //##########################################################//
    //### CHECK LANDSCAPE IS OK FOR AVERAGING & INTERPLATION ###//
    //##########################################################//
    chi2_data.limit(1, 0, min_abs.y*5);  // focus on the area near the absolute minimum
    if (chi2_data.size_rows() < 10) {       // if we have too few points after imposing the limit, we must sample some more
        Limit bounds;                       // first we determine the bounds of the area we want to sample
        if (chi2_data.size_rows() < 3) {    // if we only have one or two points, sample the area between the neighbouring points
            double s = (param.bounds->max - param.bounds->min)/settings::fit::max_iterations;
            bounds = within_levels({min_abs.x - s, min_abs.x + s});
        }
        else { // otherwise just use the new bounds of the limited landscape
            bounds = chi2_data.span(0);
        }

        // prepare a new minimizer with the new bounds
        console::print_warning("Function is varying strongly. Sampling more points around the minimum.");
        mini::LimitedScan mini2(func, mini::Parameter("cutoff", bounds), settings::fit::max_iterations/4);
        {
            auto l = mini2.landscape(settings::fit::max_iterations/2);
            scanned.append(l);
            chi2_data = l.as_dataset();
        }
        chi2_data.sort(0);
        min_abs = landscape_minimum(chi2_data);
        console::print_text_minor("New minimum at " + std::to_string(min_abs.x) + " with chi2 " + std::to_string(min_abs.y));
        chi2_data.limit(1, 0, min_abs.y*5);

        if (chi2_data.size_rows() < 10) {
            throw except::unexpected("ImageStack::fit: Could not sample enough points around the minimum. Function varies too much.");
        }
    }

    Dataset scan_masses = mass_table();
    {
        auto l = scanned.as_dataset();
        info.evaluated = as_landscape(l.x(), l.y(), scan_masses);
    }

    //##########################################################//
    //###         AVERAGE & INTERPLATE MORE POINTS           ###//
    //##########################################################//
    Dataset data_avg_int = chi2_data.rolling_average(7).interpolate(5); // impose a moving average filter
    info.smoothed = as_landscape(data_avg_int.x(), data_avg_int.y(), scan_masses);

    double spacing = data_avg_int.x(1)-data_avg_int.x(0); 
    auto minima = math::find_minima(data_avg_int.x(), data_avg_int.y(), static_cast<int>(0.1*data_avg_int.size()), 0.1); // find all minima. they should be fairly spaced out (10% seems reasonable?)
    {   // find the absolute minimum in the smoothed landscape
        auto tmp = data_avg_int.find_minimum(1);
        if (tmp[1] < min_abs.y) {
            console::print_warning("Warning: Absolute minimum in the smoothed landscape is different from the original minimum. Using the smoothed minimum.");
            console::print_text("Original: " + std::to_string(min_abs.x) + " " + std::to_string(min_abs.y));
            console::print_text("Smoothed: " + std::to_string(tmp[0]) + " " + std::to_string(tmp[1]));
            min_abs = {tmp[0], tmp[1]};
        }
    }

    { // keep the minima near the absolute minimum; one close to it counts as the absolute minimum itself if that is lower
        std::vector<double> cutoffs, chi2;
        for (auto m : minima) {
            if (min_abs.y*2 <= data_avg_int.y(m)) {continue;}
            Point2D p{data_avg_int.x(m), data_avg_int.y(m)};
            if (std::abs(p.x - min_abs.x) < from_level(0.5) && min_abs.y < p.y) {p = min_abs;}
            if (!cutoffs.empty() && cutoffs.back() == p.x) {continue;}
            cutoffs.push_back(p.x);
            chi2.push_back(p.y);
        }
        info.minima = as_landscape(cutoffs, chi2, scan_masses);
    }

    // update our parameter since we interpolated more points
    param.guess = min_abs.x;

    //##########################################################//
    //###             EXPLORE AREA AROUND MINIMUM            ###//
    //##########################################################//
    // if hydration is enabled, the chi2 will oscillate heavily around the minimum
    // we therefore want to sample the area near the minimum to get an average
    // new charge levels shift chi2 slightly, so the minimum is taken from the points evaluated after this
    mini::Result res;
    update_charge_levels({from_level(to_level(min_abs.x)-0.5), from_level(to_level(min_abs.x)+0.5)});
    if (settings::em::hydrate) {
        // reset evaluated points
        this->evals.clear();

        // sample the area around the minimum
        mini::MinimumExplorer explorer(func, param, settings::fit::max_iterations);
        res = explorer.minimize();

        auto explored_points = explorer.get_evaluated_points().as_dataset();
        min_abs = landscape_minimum(explored_points);
        info.near_minimum = as_landscape(explored_points.x(), explored_points.y(), mass_table());
        info.water_factors = get_fitted_water_factors_dataset();
    } 
    
    // otherwise do a quick fit to ensure we're at the very bottom of the valley
    else {
        param.bounds = within_levels({min_abs.x-3*spacing, min_abs.x+3*spacing}); // uncertainty is 3*spacing between points
        mini::Golden golden(func, param);
        res = golden.minimize();
        min_abs = landscape_minimum(golden.get_evaluated_points().as_dataset());
    }

    // Make 3D landscape plot
    if (settings::em::plot_landscapes && settings::em::hydrate) {
        mini::Landscape l;
        l.evals.reserve(1000);
        for (auto& eval : this->evals) {
            for (int j = 0; j < static_cast<int>(eval.strip.evals.size()); ++j) {
                double x = eval.cutoff;
                double y = eval.strip.evals[j].vals.front();
                double z = eval.strip.evals[j].fval;
                l.evals.push_back(mini::Evaluation({x, y}, z));
            }
        }
        plots::PlotLandscape::quick_plot(l, plots::PlotOptions({{"xlabel", "cutoff"}, {"ylabel", "c"}, {"zlabel", "$\\chi^2$"}}), settings::general::output + "chi2_data." + settings::plots::format);
    }

    // update the fitter with the optimal cutoff, such that the returned fit is actually the best one
    func({min_abs.x});
    double fval = last_fit->fval;
    assert(std::abs(fval - min_abs.y) < 1e-6 && "ImageStack::fit: The minimum found by the minimizer does not match the minimum found in the dataset.");

    std::unique_ptr<fitter::EMFitResult> emfit = std::make_unique<EMFitResult>(res, dof+3); // +3 because they'll be subtracted again by the add_fit call
    {
        auto data = fitter->get_data();
        emfit->set_data_curves(
            data.x(), 
            data.y(), 
            data.yerr(), 
            fitter->get_model_curve({last_fit->get_parameter(constants::fit::Parameters::SCALING_WATER)}), 
            fitter->get_residuals({last_fit->get_parameter(constants::fit::Parameters::SCALING_WATER)})
        );
    }
    emfit->add_fit(last_fit.get(), true);
    emfit->fval = fval;
    emfit->fevals = static_cast<int>(scanned.evals.size());
    emfit->em_info = std::move(info);
    emfit->evaluated_points = std::move(scanned);
    emfit->level = to_level(min_abs.x);
    emfit->mass = get_protein_manager()->get_excluded_volume_mass()/1e3;
    return emfit;
}

const std::vector<mini::FittedParameter>& ImageStack::get_fitted_water_factors() const {
    return water_factors;
}

Dataset ImageStack::get_fitted_water_factors_dataset() const {
    std::vector<double> x(water_factors.size()), y(water_factors.size());
    for (int i = 0; i < static_cast<int>(water_factors.size()); i++) {
        x[i] = i;
        y[i] = water_factors[i].value;
    }
    return Dataset({std::move(x), std::move(y)});
}

void ImageStack::update_charge_levels(const Limit& limit) const noexcept {
    std::vector<double> levels;
    levels.reserve(settings::em::charge_levels);
    for (int i = 0; i < settings::em::charge_levels; i++) {
        levels.push_back(limit.min + i*limit.span()/settings::em::charge_levels);
    }
    get_protein_manager()->set_charge_levels(levels);
}