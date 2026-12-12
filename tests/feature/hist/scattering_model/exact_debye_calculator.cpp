#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Molecule.h>
#include <hist/scattering_model/ExactDebyeCalculator.h>
#include <settings/GeneralSettings.h>
#include <settings/MoleculeSettings.h>

#include <support/hist_test_helper.h>

using namespace ausaxs;
using namespace ausaxs::data;

static auto exact = [] (const data::Molecule& molecule, const std::vector<double>& qvals) {
    container::Container2D<double> distances(
        static_cast<int>(molecule.get_atoms().size()), static_cast<int>(molecule.get_atoms().size())
    );
    auto atoms = molecule.get_atoms();
    for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
        for (int j = 0; j < static_cast<int>(atoms.size()); ++j) {
            distances(i, j) = atoms[i].coordinates().distance(atoms[j].coordinates());
        }
    }

    std::vector<double> I(qvals);
    for (int q = 0; q < static_cast<int>(qvals.size()); ++q) {
        double sum = 0;
        for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
            for (int j = 0; j < static_cast<int>(atoms.size()); ++j) {
                double qd = qvals[q]*distances(i, j);
                if (qd < 1e-9) {
                    sum += atoms[i].weight()*atoms[j].weight();
                } else {
                    sum += std::sin(qd)/(qd)*atoms[i].weight()*atoms[j].weight();
                }
            }
        }
        I[q] = sum*std::exp(-qvals[q]*qvals[q]);
    }
    return I;
};

// Even the ExactDebyeCalculator uses the custom vectorized code for performance, so we should test that it agrees with the naïve implementation.
TEST_CASE("ExactDebyeCalculator: works") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    std::string file = GENERATE("2epe", "diamond");
    SECTION(file) {
        data::Molecule protein("tests/files/" + file + ".pdb");
        protein.clear_hydration();

        auto qaxis = constants::axes::q_axis.sub_axis_covering(settings::axes::qmin, settings::axes::qmax).as_vector();
        auto I_exact = exact(protein, qaxis);
        auto Iq = hist::exact_debye_transform(protein, qaxis);

        REQUIRE(compare_hist(I_exact, Iq, 1e-6, 1e-6));
    }
}
