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

#ifndef CELLFIBERCONTACT_H_INCLUDED
#define CELLFIBERCONTACT_H_INCLUDED

class CellFiberContact;
#include "../Run/Run.h"

class CellFiberContact {
public:
    double k_;        // stiffness per unit fiber length (0 = off)
    double range_;    // no fiber point may come closer than this to a cell face
    double spacing_;  // distance between test points along a fiber segment
    double maxDepth_; // points more than this far inside the organoid are ignored (fixed at 1.0)
    double energy_;   // contact energy of the last step: sum of 1/2 (k ds) overlap^2
    long int nContacts_;
    bool bruteSearch_;  // search every triangle instead of using grids

    explicit CellFiberContact(Run *);
    int updateForces();

private:
    Run * run_;
};

#endif
