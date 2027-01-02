#ifndef TURBULENT_FLOW_MODELS_H
#define TURBULENT_FLOW_MODELS_H

#include <QStringList>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

#include "rbl_logger.h"
#include "rml_model.h"
#include "rsolver.h"

//! Models of turbulent flow shared by unit tests.
namespace TurbulentFlowModels
{

inline constexpr double density = 1.2;       // [kg/m^3]
inline constexpr double viscosity = 1.8e-5;  // [kg/(m*s)]
inline constexpr double height = 1.0;        // half of the channel height [m]
inline constexpr double width = 0.1;         // [m]

struct Channel
{
    uint nx;
    uint ny;
    double length;
    double speed;

    uint node(uint i, uint j, uint k) const
    {
        return i + (this->nx+1)*(j + (this->ny+1)*k);
    }
};

inline RR3Vector position(const RModel &model, uint nodeID)
{
    const RNode &node = model.getNode(nodeID);
    return RR3Vector(node.getX(),node.getY(),node.getZ());
}

inline void addQuad(RModel &model, uint groupID, uint n0, uint n1, uint n2, uint n3)
{
    const uint ids[2][3] = { {n0,n1,n2}, {n0,n2,n3} };
    for (const auto &id : ids)
    {
        RElement element(R_ELEMENT_TRI1);
        for (uint i=0;i<3;i++)
        {
            element.setNodeId(i,id[i]);
        }
        model.addElement(element,true,groupID);
    }
}

//! Split a hexahedron into six tetrahedra.
inline void addHexahedron(RModel &model, const std::array<uint,8> &h, uint groupID = 0)
{
    const uint tetras[6][4] = { {0,1,2,6}, {0,2,3,6}, {0,3,7,6}, {0,7,4,6}, {0,4,5,6}, {0,5,1,6} };
    for (const auto &t : tetras)
    {
        RElement element(R_ELEMENT_TETRA1);
        for (uint n=0;n<4;n++)
        {
            element.setNodeId(n,h[t[n]]);
        }
        model.addElement(element,true,groupID);
    }
}

//! Air, inflow on surface 0, outflow on surface 1, wall on surface 2 and
//! symmetry planes on surface 4 if there is any.
inline void setUp(RModel &model, RTurbulenceModel turbulenceModel, uint nIterations, double speed, double mu)
{
    RMaterial material(RMaterial::Gas);
    material.setName("Air");
    RMaterialProperty densityProperty(RMaterialProperty::Density);
    densityProperty.add(293.15,density);
    material.add(densityProperty);
    RMaterialProperty viscosityProperty(RMaterialProperty::DynamicViscosity);
    viscosityProperty.add(293.15,mu);
    material.add(viscosityProperty);
    model.getVolume(0).setName("Air");
    model.getVolume(0).setMaterial(material);

    RBoundaryCondition inflowBc(R_BOUNDARY_CONDITION_INFLOW_VELOCITY);
    inflowBc.getComponent(inflowBc.findComponentPosition(R_VARIABLE_VELOCITY)).add(0.0,speed);
    model.getSurface(0).addBoundaryCondition(inflowBc);
    RBoundaryCondition outflowBc(R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    outflowBc.getComponent(outflowBc.findComponentPosition(R_VARIABLE_PRESSURE)).add(0.0,0.0);
    model.getSurface(1).addBoundaryCondition(outflowBc);
    model.getSurface(2).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_WALL));
    if (model.getNSurfaces() > 4)
    {
        model.getSurface(4).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS));
    }

    model.getProblemSetup().getFluidSetup().setTurbulenceModel(turbulenceModel);

    RProblemTaskItem taskTree;
    taskTree.setNIterations(nIterations);
    taskTree.setCvgValue(1.0e-6);
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID));
    model.setProblemTaskTree(taskTree);

    // Gravity would work against the constant pressure at the outflow.
    REnvironmentCondition gravity(R_ENVIRONMENT_CONDITION_G_ACCELERATION);
    for (uint i=0;i<gravity.size();i++)
    {
        while (gravity.getComponent(i).size() > 0)
        {
            gravity.getComponent(i).remove(uint(0));
        }
        gravity.getComponent(i).add(0.0,0.0);
    }
    model.getVolume(0).addEnvironmentCondition(gravity);

    model.getMatrixSolverConf(RMatrixSolverConf::GMRES).setOutputFrequency(0);
    model.getMatrixSolverConf(RMatrixSolverConf::GMRES).setNInnerIterations(200);
}

inline void setUpTimeSolver(RModel &model, uint nTimeSteps, double timeStepSize)
{
    RTimeSolver &timeSolver = model.getTimeSolver();
    timeSolver.setEnabled(true);
    timeSolver.setTimeMarchApproximation(R_TIME_MARCH_BACKWARD);
    timeSolver.setTimes(RTimeSolver::findTimesVector(nTimeSteps,0.0,timeStepSize));
    timeSolver.setInputNTimeSteps(nTimeSteps);
    timeSolver.setInputStartTime(0.0);
    timeSolver.setInputTimeStepSize(timeStepSize);
    timeSolver.setOutputFrequency(0);
}

//! Lower half of a channel between two plates, one element wide. The wall is at
//! Y = 0, the symmetry plane at Y = height, flow goes along X.
inline RModel buildChannel(const Channel &c, RTurbulenceModel turbulenceModel, uint nIterations, double mu = viscosity)
{
    RModel model;

    model.setNNodes((c.nx+1)*(c.ny+1)*2);
    for (uint k=0;k<2;k++)
    {
        for (uint j=0;j<=c.ny;j++)
        {
            for (uint i=0;i<=c.nx;i++)
            {
                model.getNode(c.node(i,j,k)).set(c.length*double(i)/double(c.nx),height*double(j)/double(c.ny),width*double(k));
            }
        }
    }

    for (uint j=0;j<c.ny;j++)
    {
        for (uint i=0;i<c.nx;i++)
        {
            addHexahedron(model,{ c.node(i,j,0),c.node(i+1,j,0),c.node(i+1,j+1,0),c.node(i,j+1,0),
                                  c.node(i,j,1),c.node(i+1,j,1),c.node(i+1,j+1,1),c.node(i,j+1,1) });
        }
    }

    // Inflow, outflow, wall, symmetry plane, sides
    for (uint j=0;j<c.ny;j++)
    {
        addQuad(model,0,c.node(0,j,0),c.node(0,j,1),c.node(0,j+1,1),c.node(0,j+1,0));
    }
    for (uint j=0;j<c.ny;j++)
    {
        addQuad(model,1,c.node(c.nx,j,0),c.node(c.nx,j+1,0),c.node(c.nx,j+1,1),c.node(c.nx,j,1));
    }
    for (uint i=0;i<c.nx;i++)
    {
        addQuad(model,2,c.node(i,0,0),c.node(i+1,0,0),c.node(i+1,0,1),c.node(i,0,1));
    }
    for (uint i=0;i<c.nx;i++)
    {
        addQuad(model,3,c.node(i,c.ny,0),c.node(i,c.ny,1),c.node(i+1,c.ny,1),c.node(i+1,c.ny,0));
    }
    for (uint k=0;k<2;k++)
    {
        for (uint j=0;j<c.ny;j++)
        {
            for (uint i=0;i<c.nx;i++)
            {
                addQuad(model,4,c.node(i,j,k),c.node(i,j+1,k),c.node(i+1,j+1,k),c.node(i+1,j,k));
            }
        }
    }

    setUp(model,turbulenceModel,nIterations,c.speed,mu);
    model.getSurface(3).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS));

    return model;
}

//! Room of IEA Annex 20 (Nielsen, 1990) as a slice one element wide: 9 x 3 m, air
//! enters through a slot under the ceiling and leaves at the floor of the
//! opposite wall.
struct Room
{
    static constexpr double height = 3.0;
    static constexpr double slot = 0.168;
    static constexpr double outlet = 0.48;
    static constexpr double speed = 0.455;
    static constexpr uint nSlot = 3;
    static constexpr uint nOutlet = 4;

    std::vector<double> x;
    std::vector<double> y;

    Room()
    {
        // Nodes are denser at the walls.
        const uint n = 8;
        for (uint i=0;i<n;i++)
        {
            this->x.push_back(height*std::pow(double(i)/double(n),1.4));
        }
        for (uint i=0;i<n;i++)
        {
            this->x.push_back(height*(1.0 + double(i)/double(n)));
        }
        for (uint i=0;i<=n;i++)
        {
            this->x.push_back(height*(3.0 - std::pow(1.0 - double(i)/double(n),1.4)));
        }
        for (uint j=0;j<nOutlet;j++)
        {
            this->y.push_back(outlet*std::pow(double(j)/double(nOutlet),1.2));
        }
        for (uint j=0;j<n;j++)
        {
            this->y.push_back(outlet + (height-slot-outlet)*0.5*(1.0 + std::tanh(1.3*(2.0*double(j)/double(n) - 1.0))/std::tanh(1.3)));
        }
        for (uint j=0;j<=nSlot;j++)
        {
            this->y.push_back(height - slot + slot*double(j)/double(nSlot));
        }
    }

    uint nx() const { return uint(this->x.size()) - 1; }
    uint ny() const { return uint(this->y.size()) - 1; }

    uint node(uint i, uint j, uint k) const
    {
        return i + (this->nx()+1)*(j + (this->ny()+1)*k);
    }
};

inline RModel buildRoom(const Room &r, RTurbulenceModel turbulenceModel, uint nIterations)
{
    RModel model;
    const uint nx = r.nx();
    const uint ny = r.ny();

    model.setNNodes((nx+1)*(ny+1)*2);
    for (uint k=0;k<2;k++)
    {
        for (uint j=0;j<=ny;j++)
        {
            for (uint i=0;i<=nx;i++)
            {
                model.getNode(r.node(i,j,k)).set(r.x[i],r.y[j],width*double(k));
            }
        }
    }
    for (uint j=0;j<ny;j++)
    {
        for (uint i=0;i<nx;i++)
        {
            addHexahedron(model,{ r.node(i,j,0),r.node(i+1,j,0),r.node(i+1,j+1,0),r.node(i,j+1,0),
                                  r.node(i,j,1),r.node(i+1,j,1),r.node(i+1,j+1,1),r.node(i,j+1,1) });
        }
    }

    // Inflow, outflow, walls, ceiling, sides
    for (uint j=ny-Room::nSlot;j<ny;j++)
    {
        addQuad(model,0,r.node(0,j,0),r.node(0,j,1),r.node(0,j+1,1),r.node(0,j+1,0));
    }
    for (uint j=0;j<Room::nOutlet;j++)
    {
        addQuad(model,1,r.node(nx,j,0),r.node(nx,j+1,0),r.node(nx,j+1,1),r.node(nx,j,1));
    }
    for (uint i=0;i<nx;i++)
    {
        addQuad(model,2,r.node(i,0,0),r.node(i+1,0,0),r.node(i+1,0,1),r.node(i,0,1));
    }
    for (uint j=0;j<ny-Room::nSlot;j++)
    {
        addQuad(model,2,r.node(0,j,0),r.node(0,j,1),r.node(0,j+1,1),r.node(0,j+1,0));
    }
    for (uint j=Room::nOutlet;j<ny;j++)
    {
        addQuad(model,2,r.node(nx,j,0),r.node(nx,j+1,0),r.node(nx,j+1,1),r.node(nx,j,1));
    }
    for (uint i=0;i<nx;i++)
    {
        addQuad(model,3,r.node(i,ny,0),r.node(i,ny,1),r.node(i+1,ny,1),r.node(i+1,ny,0));
    }
    for (uint k=0;k<2;k++)
    {
        for (uint j=0;j<ny;j++)
        {
            for (uint i=0;i<nx;i++)
            {
                addQuad(model,4,r.node(i,j,k),r.node(i,j+1,k),r.node(i+1,j+1,k),r.node(i+1,j,k));
            }
        }
    }

    // Edges of the slot belong to walls and have no velocity, the rest has to
    // carry the whole flow rate.
    const double inflowSpeed = Room::speed*double(Room::nSlot)/double(Room::nSlot-1);
    setUp(model,turbulenceModel,nIterations,inflowSpeed,viscosity);
    // Ceiling
    model.getSurface(3).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_WALL));

    return model;
}

inline bool runSolver(RModel &model, QString &errorMessage)
{
    try
    {
        RSolver solver(model,QString(),QString());
        solver.run();
    }
    catch (const RError &error)
    {
        errorMessage = error.getMessage();
        return false;
    }
    return true;
}

inline QStringList flowWarnings;

inline void collectFlowWarnings(const RMessage &message)
{
    if (message.getType() == RMessage::Warning && (message.contains("outflow") || message.contains("Reynolds number")))
    {
        flowWarnings.append(message);
    }
}

//! Run the solver and return warnings about lost flow and high Reynolds number.
inline bool runSolver(RModel &model, QString &errorMessage, QStringList &warnings)
{
    const RLogHandler logHandler = RLogger::getInstance().getLogHandler();
    flowWarnings.clear();
    RLogger::getInstance().setLogHandler(collectFlowWarnings);
    const bool success = runSolver(model,errorMessage);
    RLogger::getInstance().flush();
    RLogger::getInstance().setLogHandler(logHandler);
    warnings = flowWarnings;
    return success;
}

inline double value(const RModel &model, RVariableType variableType, uint id, uint component = 0)
{
    const uint variablePosition = model.findVariable(variableType);
    if (variablePosition == RConstants::eod)
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return model.getVariable(variablePosition).getValue(component,id);
}

//! Pressure gradient in the second half of the channel [Pa/m].
inline double pressureGradient(const RModel &model, const Channel &c)
{
    const uint i1 = c.nx/2;
    const uint i2 = c.nx - c.nx/10;
    const double p1 = value(model,R_VARIABLE_PRESSURE,c.node(i1,c.ny/2,0));
    const double p2 = value(model,R_VARIABLE_PRESSURE,c.node(i2,c.ny/2,0));
    return (p1 - p2) / (c.length*double(i2-i1)/double(c.nx));
}

}

#endif // TURBULENT_FLOW_MODELS_H
