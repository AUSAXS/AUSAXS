// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <data/Molecule.h>

#include <data/Body.h>
#include <data/state/UnboundSignaller.h>
#include <dataset/SimpleDataset.h>
#include <grid/Grid.h>
#include <grid/exv/ExvVolume.h>
#include <hist/histogram_manager/HistogramManagerFactory.h>
#include <hist/histogram_manager/IHistogramManager.h>
#include <hist/histogram_manager/IPartialHistogramManager.h>
#include <hist/scattering_model/DistanceHistogram.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <hist/scattering_model/amplitude/ScatteringAmplitude.h>
#include <hydrate/generation/HydrationFactory.h>
#include <io/Writer.h>
#include <settings/All.h>
#include <utility/Console.h>
#include <utility/Logging.h>

#include <cassert>
#include <functional>
#include <numeric>
#include <optional>

using namespace ausaxs;
using namespace ausaxs::hist;
using namespace ausaxs::data;

Molecule::Molecule() : grid(nullptr), phm(nullptr), hydration_strategy(nullptr) {}

Molecule::Molecule(Molecule&& other) noexcept {*this = std::move(other);}

Molecule::~Molecule() = default;

Molecule::Molecule(std::vector<Body>&& bodies) : bodies(std::move(bodies)), grid(nullptr), phm(nullptr), hydration_strategy(nullptr) {
    initialize();
}

Molecule::Molecule(const std::vector<Body>& bodies) : bodies(bodies), grid(nullptr), phm(nullptr), hydration_strategy(nullptr) {
    initialize();
}

Molecule::Molecule(const io::File& input) : Molecule() {
    bodies = {Body(input)};
    initialize();
}

Molecule::Molecule(const std::vector<std::string>& input) : Molecule()  {
    for (const std::string& str : input) {
        bodies.emplace_back(str);
    }
    initialize();
}

Molecule& Molecule::operator=(Molecule&& other) noexcept {
    logging::log("Molecule move-assign");
    if (this == &other) {return *this;}
    bodies = std::move(other.bodies);
    grid = std::move(other.grid);
    grid_atom_count = other.grid_atom_count; // must follow the grid, or it would immediately be considered stale and discarded
    auto_weighted_bins = other.auto_weighted_bins; // a property of the structure, which moved along
    weights_probe = other.weights_probe; // likewise, the weights moved along with the bodies
    initialize(); // reinitialize since some of the members contains pointers to the old object
    return *this;
}

namespace {
    // Whether anything forces the bins to be weighted (e.g. a grid-based exv model or because the user specified it). 
    bool forced_weighted_bins() {
        if (hist::factory::uses_grid_exv()) {return true;}
        if (settings::hist::weighted_bins->is_auto()) {return settings::exv::exv_method == settings::exv::ExvMethod::Vacuum;}
        return settings::hist::weighted_bins->is_true();
    }

    // Whether the molecule can decide on whether to use weighted bins.
    bool auto_bins_allowed() {return settings::hist::weighted_bins->is_auto() && !forced_weighted_bins();}

    // The initial state of a new manager. Under auto they are unweighted until the molecule has decided otherwise, since most molecules
    // are disordered: their first calculation is then also their final one.
    bool initial_weighted_bins(std::optional<bool> decision) {
        return auto_bins_allowed() ? decision.value_or(false) : forced_weighted_bins();
    }
}

void Molecule::lazy_histogram_manager_init() const {
    if (phm != nullptr) {return;}
    phm = hist::factory::construct_histogram_manager(this, initial_weighted_bins(auto_weighted_bins));
    bind_body_signallers();
}

bool Molecule::uses_weighted_bins() const {
    if (!auto_bins_allowed()) {return forced_weighted_bins();}
    if (!auto_weighted_bins.has_value()) {(void) get_histogram();} // decides
    return *auto_weighted_bins;
}

void Molecule::reset_histogram_manager() {
    phm = nullptr;
    bind_body_signallers(); // the bodies would otherwise keep signalling into the destroyed manager
}

Molecule::ProbeState Molecule::ProbeState::current() {
    return {
        settings::scattering::radiation,
        settings::scattering::xray::solvent_density,
        settings::scattering::neutron::solvent_density,
        settings::scattering::neutron::exchange_efficiency
    };
}

bool Molecule::ProbeState::weights_differ(const ProbeState& other) const {
    if (radiation != other.radiation) {return true;}
    if (radiation == settings::scattering::Radiation::XRay) {return false;} // the X-ray weights do not depend on the solvent
    return neutron_solvent_density != other.neutron_solvent_density || neutron_exchange_efficiency != other.neutron_exchange_efficiency;
}

void Molecule::refresh_weights() const {
    auto state = ProbeState::current();
    if (weights_probe == state) {return;}
    bool weights_changed = weights_probe.weights_differ(state);
    weights_probe = state;
    phm = nullptr; // every cached histogram depends on the weights and the solvent density, so let the lazy init rebuild the manager
    if (!weights_changed) {return;}

    int unchanged = 0;
    for (auto& body : const_cast<std::vector<Body>&>(bodies)) {
        unchanged += static_cast<int>(!body.refresh_weights());
    }
    if (unchanged != 0) {
        console::print_warning(
            "Molecule::refresh_weights: The scattering probe or solvent settings were changed after this molecule was created, but " + std::to_string(unchanged) +
            " of its bodies carry weights which cannot be recomputed. Reload the molecule to use the new settings."
        );
    }
}

void Molecule::initialize() {
    logging::log("initializing Molecule");
    reset_histogram_manager();
}

void Molecule::translate(const Vector3<double>& v) {
    for (auto& body : bodies) {
        body.translate(v);
    }
}

SimpleDataset Molecule::simulate_dataset(bool add_noise) const {
    SimpleDataset data = SimpleDataset::simulate(get_histogram()->debye_transform().as_dataset());
    data.reduce(settings::fit::N, true);
    if (add_noise) {data.simulate_noise();}
    return data;
}

void Molecule::save(const io::File& path) const {
    io::Writer::write({*this}, path);
}

double Molecule::get_molar_mass(bool include_waters) const {
    return std::transform_reduce(bodies.begin(), bodies.end(), 0.0, std::plus{},
        [include_waters] (const Body& body) {return body.get_molar_mass(include_waters);}
    );
}

double Molecule::get_absolute_mass(bool include_waters) const {
    return std::transform_reduce(bodies.begin(), bodies.end(), 0.0, std::plus{},
        [include_waters] (const Body& body) {return body.get_absolute_mass(include_waters);}
    );
}

double Molecule::get_excluded_volume_mass() const {
    return get_volume_grid()*constants::mass::density::protein;
}

double Molecule::get_total_atomic_charge() const {
    refresh_weights();
    return std::transform_reduce(bodies.begin(), bodies.end(), 0.0, std::plus{}, [] (const Body& body) {return body.get_total_atomic_charge();});
}

double Molecule::get_Rg(bool include_waters) const {
    refresh_weights();
    Vector3<double> cm = get_cm(include_waters);
    double Rg = 0;

    // Rg is defined as the RMS average distance of each _electron_ from the center of mass, so multiply each atom by its effective charge
    for (const auto& a : iterate_atoms()) {
        Rg += cm.distance2(a.coordinates())*a.weight();
    }

    // return the RMS
    double Z = get_total_atomic_charge();
    assert(Z != 0 && "Molecule::get_Rg: Division by zero. The molecule has no atoms.");
    return std::sqrt(Rg/get_total_atomic_charge());
}

double Molecule::get_excess_charge() const {
    double V = get_volume_grid();
    double Z_molecule = get_total_atomic_charge();
    double Z_water = settings::internal_state::solvent_density()*V;
    return Z_molecule - Z_water;
}

double Molecule::get_excess_charge_density() const {
    double V = get_volume_grid();
    double Z_molecule = get_total_atomic_charge();
    double Z_water = settings::internal_state::solvent_density()*V;
    return (Z_molecule - Z_water)/V;
}

double Molecule::get_excess_mass_density() const {
    double V = get_volume_grid();

    // the grid volume is dry - waters are never added to it - so the mass must be dry as well
    double m_molecule = get_absolute_mass(false);

    double m_water = constants::mass::density::water*V;
    return (m_molecule - m_water)/V;
}

double Molecule::get_volume_grid() const {
    return get_grid()->get_volume();
}

double Molecule::get_volume_vdw() const {
    return std::transform_reduce(bodies.begin(), bodies.end(), 0.0, std::plus{}, [] (const Body& body) {return body.get_volume_vdw();});
}

double Molecule::get_volume_exv(double d) const {
    return grid::exv::get_volume_exv(this, d);
}

observer_ptr<grid::Grid> Molecule::create_grid() const {
    grid = std::make_unique<grid::Grid>(bodies);
    grid_atom_count = symmetry().size_atom_total();
    return grid.get();
}

std::vector<AtomFF> Molecule::get_atoms() const {
    std::vector<AtomFF> atoms;
    atoms.reserve(size_atom());
    for (const auto& a : this->iterate_atoms()) {
        atoms.emplace_back(a);
    }
    return atoms;
}

MoleculeAtomRange<Body> Molecule::iterate_atoms() {
    return MoleculeAtomRange<Body>(bodies);
}

MoleculeAtomRange<const Body> Molecule::iterate_atoms() const {
    return MoleculeAtomRange<const Body>(bodies);
}

MoleculeWaterRange<Body> Molecule::iterate_waters() {
    return MoleculeWaterRange<Body>(bodies);
}

MoleculeWaterRange<const Body> Molecule::iterate_waters() const {
    return MoleculeWaterRange<const Body>(bodies);
}

Vector3<double> Molecule::get_cm(bool include_water) const {
    Vector3<double> cm{0, 0, 0};
    double M = 0; // total mass

    for (const auto& atom : this->iterate_atoms()) {
        double m = constants::mass::get_mass(atom.form_factor_type());
        M += m;
        cm += atom.coordinates()*m;
    }
    if (include_water) {
        for (const auto& water : this->iterate_waters()) {
            double m = constants::mass::get_mass(ausaxs::data::Water::form_factor_type());
            M += m;
            cm += water.coords*m;
        }
    }
    assert(M != 0 && "Molecule::get_cm: Division by zero. The molecule has no atoms.");
    return cm/M;
}

std::vector<Water> Molecule::get_waters() const {
    std::vector<Water> waters;
    waters.reserve(size_water());
    for (const auto& w : this->iterate_waters()) {
        waters.emplace_back(w);
    }
    return waters;
}

void Molecule::generate_new_hydration() {
    clear_hydration();
    if (hydration_strategy == nullptr) {
        hydration_strategy = hydrate::factory::construct_hydration_generator(this);
    }
    hydration_strategy->hydrate();
    signal_modified_hydration_layer();
}

observer_ptr<hydrate::HydrationStrategy> Molecule::get_hydration_generator() const {
    return hydration_strategy.get();
}

void Molecule::set_hydration_generator(std::unique_ptr<hydrate::HydrationStrategy> manager) {
    hydration_strategy = std::move(manager);
}

std::unique_ptr<hist::IScatteringModel> Molecule::get_histogram() const {
    auto histogram = get_histogram_manager()->calculate_all();
    if (!auto_bins_allowed() || auto_weighted_bins) {return histogram;}

    // Under auto, the first calculation decides whether its unweighted bins are good enough, and is redone with weighted bins if not.
    auto_weighted_bins = histogram->is_highly_ordered(); // unweighted bins would distort the profile of an ordered molecule
    if (!*auto_weighted_bins) {
        console::print_text("Molecule: weighted bins disabled automatically (disordered structure).");
        return histogram;
    }
    console::print_text("Molecule: weighted bins enabled automatically (ordered structure); recalculating distance histogram.");
    phm = hist::factory::construct_histogram_manager(this, phm->get_type(), true);
    bind_body_signallers();
    return phm->calculate_all();
}

std::unique_ptr<hist::DistanceHistogram> Molecule::get_total_histogram() const {
    if (auto_bins_allowed() && !auto_weighted_bins) {return get_histogram();} // the decision needs the atom-atom component
    return get_histogram_manager()->calculate();
}

std::unique_ptr<hist::ScatteringAmplitude> Molecule::get_scattering_amplitude() const {
    return get_histogram_manager()->get_scattering_amplitude();
}

observer_ptr<grid::Grid> Molecule::get_grid() const {
    if (grid != nullptr && is_grid_stale()) {grid = nullptr;}
    return grid == nullptr ? create_grid() : grid.get();
}

bool Molecule::is_grid_stale() const {
    return symmetry().size_atom_total() != grid_atom_count;
}

void Molecule::set_grid(grid::Grid&& grid) {
    this->grid = std::make_unique<grid::Grid>(std::move(grid));
    grid_atom_count = symmetry().size_atom_total();
}

void Molecule::set_grid(std::unique_ptr<grid::Grid> grid) {
    this->grid = std::move(grid);
    grid_atom_count = symmetry().size_atom_total();
}

void Molecule::clear_grid() {
    grid = nullptr;
}

void Molecule::clear_hydration() {
    for (auto& body : bodies) {
        body.clear_hydration();
    }
    if (grid != nullptr) {grid->clear_waters();}
    signal_modified_hydration_layer();
}

int Molecule::size_body() const {
    return static_cast<int>(bodies.size());
}

int Molecule::size_atom() const {
    return std::transform_reduce(bodies.begin(), bodies.end(), 0, std::plus{}, [] (const Body& body) {return body.size_atom();});
}

int Molecule::size_water() const {
    return std::transform_reduce(bodies.begin(), bodies.end(), 0, std::plus{}, [] (const Body& body) {return body.size_water();});
}

void Molecule::center() {
    Vector3<double> cm = get_cm();
    assert(cm.magnitude() != 0 && "Center of mass is zero. This is probably unintentional.");
    translate(-get_cm());
}

void Molecule::signal_modified_hydration_layer() const {
    if (phm == nullptr) {return;}

    // send signal to the histogram manager if relevant
    if (auto* cast = dynamic_cast<IPartialHistogramManager*>(phm.get()); cast) {
        cast->signal_modified_hydration_layer();
    }
}

void Molecule::bind_body_signallers() const {
    auto* cast = dynamic_cast<hist::IPartialHistogramManager*>(phm.get());
    if (cast == nullptr) {
        // There is no manager, or it does not track the bodies, so nothing may receive their signals. The bodies
        // get a dummy signaller instead, since the one they hold may point into a manager that no longer exists.
        for (const auto& body : bodies) {
            body.register_probe(std::make_shared<signaller::UnboundSignaller>());
        }
        return;
    }

    assert(cast->body_size == size_body() && "Molecule::bind_body_signallers: body size mismatch.");
    for (int i = 0; i < size_body(); i++) {
        bodies[i].register_probe(cast->get_probe(i));
    }
}

observer_ptr<IHistogramManager> Molecule::get_histogram_manager() {
    refresh_weights();
    lazy_histogram_manager_init();
    return phm.get();
}

observer_ptr<IHistogramManager> Molecule::get_histogram_manager() const {
    refresh_weights();
    lazy_histogram_manager_init();
    return phm.get();
}

void Molecule::set_histogram_manager(std::unique_ptr<hist::IHistogramManager> manager)  {
    phm = std::move(manager);
    bind_body_signallers();
}

void Molecule::set_histogram_manager(settings::hist::HistogramManagerChoice choice) {
    phm = hist::factory::construct_histogram_manager(this, choice, initial_weighted_bins(auto_weighted_bins));
    bind_body_signallers();
}

Body& Molecule::get_body(int index) {return bodies[index];}
const Body& Molecule::get_body(int index) const {return bodies[index];}

std::vector<Body>& Molecule::get_bodies() {return bodies;}

const std::vector<Body>& Molecule::get_bodies() const {return bodies;}

symmetry::detail::MoleculeSymmetryFacade Molecule::symmetry() const {
    return {this};
}

bool Molecule::equals_content(const Molecule& other) const {
    if (size_body() != other.size_body()) {
        return false;
    }

    for (int i = 0; i < size_body(); i++) {
        if (get_body(i).equals_content(other.get_body(i))) {
            return false;
        }
    }
    return true;
}