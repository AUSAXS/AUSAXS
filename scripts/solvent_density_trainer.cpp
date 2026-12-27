// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

// Train the solvent density of the solvent density model. Compiled and run by generate_solvent_tables.py; not part of the build.
//
// The density relative to bulk at a point is g = exp(y(z) - y(0)), where y is a small network, see tables::Network. Its input z is a sum over the
// heavy atoms within reach, with contributions tabulated by class, distance and direction. The parameters maximize the likelihood of the waters
// of the simulations for a Poisson process of this density,
//      sum_waters ln g - int n (g-1) dV,
// where the integral is a sum over random points.

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <random>
#include <span>
#include <string>
#include <vector>

// these must agree with SolventTables.h
constexpr int classes = 13, channels = 7, knots = 36;
constexpr float reach = 7, highest = 3.5;
constexpr float knot(float d) {return d < 4.4f ? (d - 2)*10 : 24 + (d - 4.4f)*(11/2.6f);}

constexpr int max_width = 64;
int features, hidden;

struct Frame {
    std::vector<float> atoms, axes, normals, waters, points;
    std::vector<int> atom_classes;
    float waters_per_point;
    bool held_out;

    // the atoms, sorted into cells of half the reach
    std::vector<std::vector<int>> cells;
    std::array<float, 3> origin;
    std::array<int, 3> extent;

    std::array<int, 3> cell(const float* p) const {
        std::array<int, 3> c;
        for (int k = 0; k < 3; ++k) {c[k] = static_cast<int>(std::floor((p[k] - origin[k])/(reach/2)));}
        return c;
    }

    void fill_cells() {
        std::array<float, 3> last;
        for (int k = 0; k < 3; ++k) {
            origin[k] = last[k] = atoms[k];
            for (std::size_t i = k; i < atoms.size(); i += 3) {
                origin[k] = std::min(origin[k], atoms[i]);
                last[k] = std::max(last[k], atoms[i]);
            }
        }
        extent = cell(last.data());
        for (auto& e : extent) {++e;}
        cells.resize(extent[0]*extent[1]*extent[2]);
        for (int i = 0; i < static_cast<int>(atom_classes.size()); ++i) {
            auto c = cell(&atoms[3*i]);
            cells[(c[0]*extent[1] + c[1])*extent[2] + c[2]].push_back(i);
        }
    }
};

struct Neighbour {
    int index;                              // of its first parameter for a feature
    bool last;                              // whether the next knot is the last one, where the contribution vanishes
    float t;                                // the position between the two knots
    std::array<float, channels> direction;
};

void find_neighbours(const Frame& frame, const float* p, std::vector<Neighbour>& neighbours) {
    neighbours.clear();
    auto c = frame.cell(p);
    std::array<int, 3> low, high;
    for (int k = 0; k < 3; ++k) {
        low[k] = std::max(0, c[k] - 2);
        high[k] = std::min(frame.extent[k] - 1, c[k] + 2);
    }
    auto project = [] (const float* d, const float* v) {return d[0]*v[0] + d[1]*v[1] + d[2]*v[2];};
    for (int x = low[0]; x <= high[0]; ++x) {
        for (int y = low[1]; y <= high[1]; ++y) {
            for (int z = low[2]; z <= high[2]; ++z) {
                for (int i : frame.cells[(x*frame.extent[1] + y)*frame.extent[2] + z]) {
                    float d[3] = {p[0] - frame.atoms[3*i], p[1] - frame.atoms[3*i+1], p[2] - frame.atoms[3*i+2]};
                    float r2 = project(d, d);
                    if (reach*reach <= r2) {continue;}
                    float r = std::sqrt(r2), position = std::max(0.f, knot(r));
                    int k = std::min(static_cast<int>(position), knots - 2);
                    float a = project(d, &frame.axes[3*i])/r, n = project(d, &frame.normals[3*i])/r;
                    neighbours.push_back({
                        (frame.atom_classes[i]*knots + k)*channels, k == knots - 2, std::min(position - k, 1.f), {1, a, a*a, a*a*a, n*n, n*n*a, a*a*a*a}
                    });
                }
            }
        }
    }
}

// the layout of the parameters
struct Offsets {
    std::size_t per_feature = classes*knots*channels;
    std::size_t input = features*per_feature;
    std::size_t input_bias = input + hidden*features;
    std::size_t hidden_weights = input_bias + hidden;
    std::size_t hidden_bias = hidden_weights + hidden*hidden;
    std::size_t output = hidden_bias + hidden;
    std::size_t direct = output + hidden + 1; // the one in between is an unused constant
    std::size_t size = direct + features;
};

std::vector<float> initialize(const Offsets& at, std::mt19937& generator) {
    std::vector<float> p(at.size);
    std::normal_distribution<float> normal;
    auto fill = [&] (std::size_t begin, std::size_t size, float width) {for (std::size_t i = begin; i < begin + size; ++i) {p[i] = width*normal(generator);}};
    fill(0, at.input, 0.02f);
    fill(at.input, hidden*features, 1/std::sqrt(static_cast<float>(features)));
    fill(at.hidden_weights, hidden*hidden, 1/std::sqrt(static_cast<float>(hidden)));
    fill(at.output, hidden, 0.1f/std::sqrt(static_cast<float>(hidden)));
    fill(at.direct, features, 0.3f);
    return p;
}

/**
 * Evaluate ln g, and add its gradient times slope(ln g) to @a gradient if that is given.
 */
template<typename F>
float evaluate(const Offsets& at, const std::vector<float>& p, const std::vector<Neighbour>& neighbours, std::vector<float>* gradient, F&& slope) {
    std::array<float, max_width> z{};
    for (const auto& atom : neighbours) {
        for (int m = 0; m < features; ++m) {
            const float* table = &p[m*at.per_feature + atom.index];
            float first = 0, second = 0;
            for (int l = 0; l < channels; ++l) {
                first += table[l]*atom.direction[l];
                second += table[channels + l]*atom.direction[l];
            }
            z[m] += first*(1 - atom.t) + (atom.last ? 0 : second*atom.t);
        }
    }

    struct Layers {std::array<float, max_width> first, second;};
    auto forward = [&] (const std::array<float, max_width>& z, Layers& layers) {
        float y = 0;
        for (int i = 0; i < hidden; ++i) {
            float v = p[at.input_bias + i];
            for (int m = 0; m < features; ++m) {v += p[at.input + i*features + m]*z[m];}
            layers.first[i] = std::tanh(v);
        }
        for (int i = 0; i < hidden; ++i) {
            float v = p[at.hidden_bias + i];
            for (int j = 0; j < hidden; ++j) {v += p[at.hidden_weights + i*hidden + j]*layers.first[j];}
            layers.second[i] = std::tanh(v);
            y += p[at.output + i]*layers.second[i];
        }
        for (int m = 0; m < features; ++m) {y += p[at.direct + m]*z[m];}
        return y;
    };
    Layers here, bulk;
    const std::array<float, max_width> undisturbed{};
    float log_g = forward(z, here) - forward(undisturbed, bulk);
    if (highest < log_g) {return highest;}
    if (!gradient) {return log_g;}

    float scale = slope(log_g);
    auto& g = *gradient;
    std::array<float, max_width> dz{};
    auto backward = [&] (const std::array<float, max_width>& z, const Layers& layers, float scale, bool propagate) {
        std::array<float, max_width> d_first{};
        for (int i = 0; i < hidden; ++i) {
            g[at.output + i] += scale*layers.second[i];
            float d = scale*p[at.output + i]*(1 - layers.second[i]*layers.second[i]);
            g[at.hidden_bias + i] += d;
            for (int j = 0; j < hidden; ++j) {
                g[at.hidden_weights + i*hidden + j] += d*layers.first[j];
                d_first[j] += d*p[at.hidden_weights + i*hidden + j];
            }
        }
        for (int i = 0; i < hidden; ++i) {
            float d = d_first[i]*(1 - layers.first[i]*layers.first[i]);
            g[at.input_bias + i] += d;
            for (int m = 0; propagate && m < features; ++m) {
                g[at.input + i*features + m] += d*z[m];
                dz[m] += d*p[at.input + i*features + m];
            }
        }
        for (int m = 0; propagate && m < features; ++m) {
            g[at.direct + m] += scale*z[m];
            dz[m] += scale*p[at.direct + m];
        }
    };
    backward(z, here, scale, true);
    backward(undisturbed, bulk, -scale, false);
    for (const auto& atom : neighbours) {
        for (int m = 0; m < features; ++m) {
            float* table = &g[m*at.per_feature + atom.index];
            float first = dz[m]*(1 - atom.t), second = atom.last ? 0 : dz[m]*atom.t;
            for (int l = 0; l < channels; ++l) {
                table[l] += first*atom.direction[l];
                table[channels + l] += second*atom.direction[l];
            }
        }
    }
    return log_g;
}

std::vector<Frame> read(const char* path, bool held_out) {
    FILE* file = std::fopen(path, "rb");
    auto get = [&] <typename T> (std::vector<T>& v, std::size_t size) {
        v.resize(size);
        if (!file || std::fread(v.data(), sizeof(T), size, file) != size) {
            std::fprintf(stderr, "Could not read %s.\n", path);
            std::exit(1);
        }
    };
    std::vector<int> count, sizes;
    std::vector<float> value;
    get(count, 1);
    std::vector<Frame> frames(count[0]);
    for (auto& frame : frames) {
        get(sizes, 3);
        get(value, 1);
        frame.waters_per_point = value[0];
        frame.held_out = held_out;
        get(frame.atoms, 3*sizes[0]);
        get(frame.atom_classes, sizes[0]);
        get(frame.axes, 3*sizes[0]);
        get(frame.normals, 3*sizes[0]);
        get(frame.waters, 3*sizes[1]);
        get(frame.points, 3*sizes[2]);
        frame.fill_cells();
    }
    std::fclose(file);
    return frames;
}

// usage: trainer <output> <held-out fold> <features> <hidden> <epochs> <weight decay> <fold>:<file> ...
int main(int argc, char** argv) {
    if (argc < 8) {return 1;}
    int fold = std::atoi(argv[2]), epochs = std::atoi(argv[5]);
    features = std::atoi(argv[3]);
    hidden = std::atoi(argv[4]);
    float decay = std::atof(argv[6]);
    if (max_width < std::max(features, hidden)) {return 1;}
    std::vector<Frame> frames;
    for (int i = 7; i < argc; ++i) {
        std::string argument = argv[i];
        auto split = argument.find(':');
        for (auto& f : read(argument.c_str() + split + 1, std::stoi(argument.substr(0, split)) == fold)) {frames.push_back(std::move(f));}
    }

    // the waters of a frame come first, followed by the points
    struct Sample {int frame, index;};
    std::vector<Sample> training, testing;
    long training_waters = 0, testing_waters = 0;
    for (int i = 0; i < static_cast<int>(frames.size()); ++i) {
        int waters = frames[i].waters.size()/3, all = waters + frames[i].points.size()/3;
        for (int j = 0; j < all; ++j) {(frames[i].held_out ? testing : training).push_back({i, j});}
        (frames[i].held_out ? testing_waters : training_waters) += waters;
    }

    std::mt19937 generator(std::random_device{}());
    Offsets at;
    auto p = initialize(at, generator);
    std::vector<std::vector<float>> gradients(omp_get_max_threads(), std::vector<float>(at.size));
    auto loss = [&] (std::span<const Sample> samples, bool train) {
        double sum = 0;
        #pragma omp parallel reduction(+:sum)
        {
            std::vector<Neighbour> neighbours;
            auto* gradient = train ? &gradients[omp_get_thread_num()] : nullptr;
            if (gradient) {std::ranges::fill(*gradient, 0);}
            #pragma omp for schedule(dynamic, 64)
            for (std::size_t i = 0; i < samples.size(); ++i) {
                const auto& frame = frames[samples[i].frame];
                int j = samples[i].index, waters = frame.waters.size()/3;
                bool water = j < waters;
                find_neighbours(frame, water ? &frame.waters[3*j] : &frame.points[3*(j - waters)], neighbours);
                float log_g = evaluate(at, p, neighbours, gradient, [&] (float v) {return water ? -1 : frame.waters_per_point*std::exp(v);});
                sum += water ? -log_g : frame.waters_per_point*std::expm1(log_g);
            }
        }
        return sum;
    };

    constexpr int batch = 16384;
    long step = 0, steps = std::max<long>(1, epochs*(training.size()/batch));
    std::vector<float> mean(at.size), square(at.size);
    for (int epoch = 1; epoch <= epochs; ++epoch) {
        std::ranges::shuffle(training, generator);
        double sum = 0;
        for (std::size_t begin = 0; begin + batch <= training.size(); begin += batch) { // Adam
            sum += loss({&training[begin], batch}, true);
            ++step;
            float rate = 1e-5 + 0.004*(step < 50 ? step/50. : (1 + std::cos(std::numbers::pi*step/steps))/2);
            float mean_scale = 1 - std::pow(0.9, step), square_scale = 1 - std::pow(0.99, step);
            #pragma omp parallel for
            for (std::size_t i = 0; i < at.size; ++i) {
                float g = 0;
                for (const auto& part : gradients) {g += part[i];}
                g = g/batch + (i < at.input ? decay*p[i] : 0);
                mean[i] = 0.9f*mean[i] + 0.1f*g;
                square[i] = 0.99f*square[i] + 0.01f*g*g;
                p[i] -= rate*mean[i]/mean_scale/(std::sqrt(square[i]/square_scale) + 1e-8f);
            }
        }
        std::printf(
            "Epoch %d: log-likelihood per water relative to bulk %.4f, held out %.4f\n", 
            epoch, -sum/training_waters, testing.empty() ? 0 : -loss(testing, false)/testing_waters
        );
        std::fflush(stdout);
    }

    FILE* file = std::fopen(argv[1], "wb");
    if (!file) {return 1;}
    std::fwrite(&features, sizeof(int), 1, file);
    std::fwrite(&hidden, sizeof(int), 1, file);
    std::fwrite(p.data(), sizeof(float), p.size(), file);
    std::fclose(file);
}
