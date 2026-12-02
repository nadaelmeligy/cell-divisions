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

#ifndef MESHVALIDATION_H_INCLUDED
#define MESHVALIDATION_H_INCLUDED

#include <unordered_map>
#include <vector>

class Box;
class Cell;
class Polygon;
class Run;
class Vertex;

// mesh checks used with validate_topology: closed polygons, closed cells, positive volumes
namespace MeshValidation {
struct CellGeometry {
    std::unordered_map<long, bool> directions;
    double volume;
};
std::vector<Vertex *> faceLoop(const Polygon & face);
void topology(const Run & run);
void positiveVolumes(const Run & run);
double signedVolume(const Cell & cell, Run & run);
CellGeometry proposedCell(const Cell & cell, Run & run);
} // namespace MeshValidation

#endif
