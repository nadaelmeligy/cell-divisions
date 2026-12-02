/* ---------------------------------------------------------------------------------
 * Copyright 2021-2023 Tao Zhang
 *
 * This file is part of TVM.
 *
 * TVM is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as
 * published by the Free Software Foundation,
 * either version 3 of the License,
 * or (at your option) any later version.
 *
 * TVM is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty
 * of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with TVM. If not, see <https://www.gnu.org/licenses/>.
 *
 * Author: Tao Zhang @ Shanghai Jiao Tong University, zhangtao.scholar@sjtu.edu.cn
 * Coauthor: Jennifer Schwarz @ Syracuse University, jschwarz@physics.syr.edu
 * ---------------------------------------------------------------------------------
 */

#ifndef RANDOM_H_INCLUDED
#define RANDOM_H_INCLUDED

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <istream>
#include <limits>
#include <ostream>
#include <random>
#include <string>

// gaussian random numbers (polar method) from a seeded mt19937_64
class Random {
public:
    void seed(std::mt19937_64::result_type seed) {
        engine_.seed(seed);
        hasSaved_ = false;
        saved_ = 0.;
    }

    std::mt19937_64 & engine() {
        return engine_;
    }

    double normal() {
        if (hasSaved_) {
            hasSaved_ = false;
            return saved_;
        }
        for (;;) {
            double x = 2. * uniform() - 1.;
            double y = 2. * uniform() - 1.;
            double r2 = x * x + y * y;
            if (r2 > 0. && r2 <= 1.) {
                double factor = std::sqrt(-2. * std::log(r2) / r2);
                saved_ = x * factor;
                hasSaved_ = true;
                return y * factor;
            }
        }
    }

    bool save(std::ostream & out) const {
        return bool(out << "tvm_rng_1\n"
                        << engine_ << '\n'
                        << hasSaved_ << ' ' << std::setprecision(std::numeric_limits<double>::max_digits10)
                        << saved_ << '\n');
    }

    bool load(std::istream & in) {
        std::string version;
        return bool(in >> version) && version == "tvm_rng_1" && bool(in >> engine_ >> hasSaved_ >> saved_) &&
               std::isfinite(saved_);
    }

private:
    double uniform() {
        return std::min(static_cast<double>(engine_()) / 18446744073709551616.0, std::nextafter(1., 0.));
    }

    std::mt19937_64 engine_;
    bool hasSaved_ = false;
    double saved_ = 0.;
};

#endif
