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

#ifndef RUN_H_INCLUDED
#define RUN_H_INCLUDED

class Run;
#include <vector>
#include <sstream>
#include "Random.h"
#include "../Vertex/Vertex.h"
#include "../Edge/Edge.h"
#include "../Polygon/Polygon.h"
#include "../Cell/Cell.h"
#include "../Energy/Volume.h"
#include "../Energy/Interface.h"
#include "../Reconnection/Reconnection.h"
#include "../ECM/Node.h"
#include "../ECM/Fiber.h"
#include "../ECM/Link.h"
#include "../Energy/FiberElasticity.h"
#include "../Energy/FiberLink.h"
#include "../Energy/CellFiberContact.h"
//#include "../Contact/Contact.h"
#include "Box.h"

class Run {
  public:
    double  dt_;    // integration time step
    double  dtr_;   // time interval of network reconnection
    double  dte_;   // time interval of updating empty cells dynamics
    double  mu_;   // inverse damping coefficient of vertex
    double  kB_;
    double  temperature_;
    int     NCell_;
    double pullForce_;
    double pullxMax_;
    double pullStartTime_;
    double pullxSelect_;
    double  simulation_time_;
    double   t_start_;
    double   t_end_;
    long int count_dump_;
    double   dump_period_;
    long int count_log_;
    double   log_period_;
    long int count_reconnect_;
    long int count_vertices_ = 0;
    long int count_edges_ = 0;
    long int count_polygons_ = 0;
    long int count_cells_ = 0;
    Cell * emptySpace_;
    Volume * volume_;
    Interface * interface_;
    FiberElasticity * fiberElasticity_;
    FiberLink * fiberLink_;
    CellFiberContact * cellFiberContact_;
//    Contact * contact_;
    Reconnection * reconnection_;
    Box * box_;
    std::stringstream verboseReconnection_;

    std::vector<Vertex *> vertices_;
    std::vector<Edge *> edges_;
    std::vector<Polygon *> polygons_;
    std::vector<Cell *> cells_;
    std::vector<Node *> nodes_;
    std::vector<Fiber *> fibers_;
    std::vector<Link *> links_;
    std::vector<Polygon *> boundaryPolygons_;
    std::vector<Edge *> boundaryEdges_;
    bool linksLoaded_;                     // links were read from links.input
    std::vector<Node *> pendingFreeNodes_; // nodes whose saved polygon was not found
    bool linkRulesPython_;                 // links are only read from links.input, never created
    bool exactFaceCenterForces_;           // exact derivative of polygon centers
    bool validateTopology_ = false;        // check the mesh and every proposed reconnection
    bool dumpVtk_ = true;                  // write vtk files
    double reconnectOrigin_ = 0.;          // reconnection times are origin + k dtr
    Random rng_;                           // random number generator for the noise
    long int reconnectSweeps_ = 0;         // number of reconnection checks

    Run();
    int     start();
    int     updatePolygonVertices();
    int     updatePolygonCells();
    int     updateCellVertices();
    int     updateCellShapeIndex();
    int     updateVertexEdges();
    int     updateVertexCells();
    int     updateEdgeCells();
    int     updateGeoinfo();
    int     updateEmptyCells();
    int     updateVerticesVelocity();
    int     updateVerticesPosition(double step);
    int     updateNodesVelocity();
    int     updateNodesPosition(double step);
    int     initializeLinks();
    int     loadLinks(std::string filename);
    int     checkLinks();
    int     updateLinks();
    int     deleteVertex(Vertex *);
    int     deleteEdge(Edge *);
    int     deletePolygon(Polygon *);
    Edge *  addEdge(Vertex *, Vertex *);
    int     dumpConfigurationVtk();
    int     dumpCellCenter();
    int     dumpCellShapeIndex();
    int     dumpCellVolume();
    int     dumpLinkInfo();
    int     dumpVertexForce();
    int     dumpTopo();
    int     dumpECM();
    int     dumpReconnection();
    int     dumpSpheroidShape();
    std::string dumpTag() const;
};

#endif
