#include <QTest>

#include <cmath>
#include <limits>

#include "rml_model.h"
#include "rsolver.h"

// Solvers on meshes of second order elements. Solutions which are polynomials
// of the second degree are represented exactly by second order elements, which
// first order ones cannot do. Solvers which do not support second order elements
// compute with their corner nodes and interpolate results to the other nodes.

namespace
{

constexpr double barLength = 1.0;   // [m]
constexpr double barSide = 0.1;     // [m]
constexpr uint   nSlices = 4;

constexpr uint leftSurface = 0;
constexpr uint rightSurface = 1;
constexpr uint lateralSurface = 2;

uint nodeId(uint i, uint j, uint k)
{
    return 4*i + 2*j + k;
}

void addTetrahedron(RModel &model, uint n1, uint n2, uint n3, uint n4)
{
    RR3Vector a(model.getNode(n1).toVector());
    RR3Vector b(model.getNode(n2).toVector());
    RR3Vector c(model.getNode(n3).toVector());
    RR3Vector d(model.getNode(n4).toVector());

    RR3Vector ab,ac,ad,cross;
    RR3Vector::subtract(b,a,ab);
    RR3Vector::subtract(c,a,ac);
    RR3Vector::subtract(d,a,ad);
    RR3Vector::cross(ab,ac,cross);
    if (RR3Vector::dot(cross,ad) < 0.0)
    {
        std::swap(n3,n4);
    }

    RElement element(R_ELEMENT_TETRA1);
    element.setNodeId(0,n1);
    element.setNodeId(1,n2);
    element.setNodeId(2,n3);
    element.setNodeId(3,n4);
    model.addElement(element,true,model.getEntityGroupID(R_ENTITY_GROUP_VOLUME,0));
}

void addTriangle(RModel &model, uint surfaceID, uint n1, uint n2, uint n3)
{
    RElement element(R_ELEMENT_TRI1);
    element.setNodeId(0,n1);
    element.setNodeId(1,n2);
    element.setNodeId(2,n3);
    model.addElement(element,true,model.getEntityGroupID(R_ENTITY_GROUP_SURFACE,surfaceID));
}

RMaterialProperty materialProperty(RMaterialProperty::Type type, double value)
{
    RMaterialProperty property(type);
    property.clear();
    property.add(293.15,value);
    return property;
}

//! Bar along the X axis made of bricks split into six tetrahedra each (Kuhn decomposition).
//! Surfaces are its left end (x = 0), its right end (x = L) and its lateral faces.
RModel buildBar(uint elementOrder, const RMaterial &material, bool lateralFaces = false)
{
    RModel model;

    model.setNNodes(4*(nSlices+1));
    for (uint i=0;i<=nSlices;i++)
    {
        for (uint j=0;j<2;j++)
        {
            for (uint k=0;k<2;k++)
            {
                model.getNode(nodeId(i,j,k)).set(barLength*double(i)/double(nSlices),double(j)*barSide,double(k)*barSide);
            }
        }
    }

    model.addVolume(RVolume());
    for (uint i=0;i<nSlices;i++)
    {
        const uint v000 = nodeId(i,0,0), v100 = nodeId(i+1,0,0);
        const uint v010 = nodeId(i,1,0), v110 = nodeId(i+1,1,0);
        const uint v001 = nodeId(i,0,1), v101 = nodeId(i+1,0,1);
        const uint v011 = nodeId(i,1,1), v111 = nodeId(i+1,1,1);
        addTetrahedron(model,v000,v100,v110,v111);
        addTetrahedron(model,v000,v110,v010,v111);
        addTetrahedron(model,v000,v010,v011,v111);
        addTetrahedron(model,v000,v011,v001,v111);
        addTetrahedron(model,v000,v001,v101,v111);
        addTetrahedron(model,v000,v101,v100,v111);
    }

    // Lateral faces are left out unless they are needed.
    for (uint i=0;i<(lateralFaces ? 3 : 2);i++)
    {
        model.addSurface(RSurface());
    }
    // End faces are cut along the diagonal the bricks are cut along.
    for (uint end=0;end<2;end++)
    {
        const uint i = end == 0 ? 0 : nSlices;
        const uint surfaceID = end == 0 ? leftSurface : rightSurface;
        addTriangle(model,surfaceID,nodeId(i,0,0),nodeId(i,1,0),nodeId(i,1,1));
        addTriangle(model,surfaceID,nodeId(i,0,0),nodeId(i,1,1),nodeId(i,0,1));
    }
    for (uint i=0;i<(lateralFaces ? nSlices : 0);i++)
    {
        // y = 0, y = a, z = 0 and z = a, each cut along the diagonal through v000 or v111.
        addTriangle(model,lateralSurface,nodeId(i,0,0),nodeId(i+1,0,0),nodeId(i+1,0,1));
        addTriangle(model,lateralSurface,nodeId(i,0,0),nodeId(i+1,0,1),nodeId(i,0,1));
        addTriangle(model,lateralSurface,nodeId(i,1,0),nodeId(i+1,1,1),nodeId(i+1,1,0));
        addTriangle(model,lateralSurface,nodeId(i,1,0),nodeId(i,1,1),nodeId(i+1,1,1));
        addTriangle(model,lateralSurface,nodeId(i,0,0),nodeId(i+1,1,0),nodeId(i+1,0,0));
        addTriangle(model,lateralSurface,nodeId(i,0,0),nodeId(i,1,0),nodeId(i+1,1,0));
        addTriangle(model,lateralSurface,nodeId(i,0,1),nodeId(i+1,0,1),nodeId(i+1,1,1));
        addTriangle(model,lateralSurface,nodeId(i,0,1),nodeId(i+1,1,1),nodeId(i,1,1));
    }
    model.getSurface(leftSurface).setName("Left");
    model.getSurface(rightSurface).setName("Right");
    if (lateralFaces)
    {
        model.getSurface(lateralSurface).setName("Lateral");
    }

    model.getVolume(0).setName("Bar");
    model.getVolume(0).setMaterial(material);

    // Element groups carry the default gravity - it is set explicitly where it is needed.
    REnvironmentCondition gravity(R_ENVIRONMENT_CONDITION_G_ACCELERATION);
    gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_X)).add(0.0,0.0);
    gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_Y)).add(0.0,0.0);
    gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_Z)).add(0.0,0.0);
    model.getVolume(0).addEnvironmentCondition(gravity);

    if (elementOrder == 2)
    {
        model.convertToSecondOrder();
    }

    model.getTimeSolver().setEnabled(false);
    for (RMatrixSolverConf::Type type : {RMatrixSolverConf::CG, RMatrixSolverConf::GMRES})
    {
        model.getMatrixSolverConf(type).setNInnerIterations(1000);
        model.getMatrixSolverConf(type).setNOuterIterations(10000);
        model.getMatrixSolverConf(type).setSolverCvgValue(1.0e-16);
        model.getMatrixSolverConf(type).setOutputFrequency(0);
    }

    return model;
}

bool runSolver(RModel &model, QString &errorMessage)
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
    catch (const std::exception &error)
    {
        errorMessage = QString(error.what());
        return false;
    }
    return true;
}

double nodeValue(const RModel &model, RVariableType type, uint component, uint nodeID)
{
    const uint position = model.findVariable(type);
    if (position == RConstants::eod)
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return model.getVariable(position).getValue(component,nodeID);
}

double elementValue(const RModel &model, RVariableType type, uint component, uint elementID)
{
    const uint position = model.findVariable(type);
    if (position == RConstants::eod)
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return model.getVariable(position).getValue(component,elementID);
}

//! Return true for nodes which are only in the middle of edges.
std::vector<bool> findMidEdgeNodes(const RModel &model)
{
    uint nCornerNodes = 0;
    const RUVector nodeBook = model.findCornerNodeBook(nCornerNodes);
    std::vector<bool> midEdgeNodes(model.getNNodes(),false);
    for (uint i=0;i<model.getNNodes();i++)
    {
        midEdgeNodes[i] = nodeBook[i] == RConstants::eod;
    }
    return midEdgeNodes;
}

//! Check that a node variable has the expected value at every node, also in the middle of edges.
template <typename Function>
void verifyNodeValues(const RModel &model, RVariableType type, uint component, Function expected, double tolerance)
{
    uint nWrong = 0;
    QString firstWrong;
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double value = nodeValue(model,type,component,i);
        const double expectedValue = expected(model.getNode(i));
        if (!(std::fabs(value - expectedValue) <= tolerance))
        {
            if (nWrong == 0)
            {
                firstWrong = QString("node %1 at x = %2: %3, expected %4").arg(i).arg(model.getNode(i).getX()).arg(value,0,'g',12).arg(expectedValue,0,'g',12);
            }
            nWrong++;
        }
    }
    QVERIFY2(nWrong == 0,qPrintable(QString("%1 of %2 nodes are wrong, first one: %3").arg(nWrong).arg(model.getNNodes()).arg(firstWrong)));
}

//! Check that values at nodes in the middle of edges are the mean of values at both ends of their edge.
void verifyInterpolatedMidEdgeNodes(const RModel &model, RVariableType type, uint nComponents)
{
    const uint position = model.findVariable(type);
    QVERIFY(position != RConstants::eod);
    const RVariable &rVariable = model.getVariable(position);
    uint nChecked = 0;
    for (uint i=0;i<model.getNElements();i++)
    {
        const RElement &rElement = model.getElement(i);
        const uint nc = RElement::getNCornerNodes(rElement.getType());
        for (uint j=0;j<RElement::getNMidEdgeNodes(rElement.getType());j++)
        {
            uint c1, c2;
            RElement::getMidEdgeNodeCorners(rElement.getType(),j,c1,c2);
            for (uint k=0;k<nComponents;k++)
            {
                const double v1 = rVariable.getValue(k,rElement.getNodeId(c1));
                const double v2 = rVariable.getValue(k,rElement.getNodeId(c2));
                const double vm = rVariable.getValue(k,rElement.getNodeId(nc+j));
                QVERIFY2(std::fabs(vm - 0.5*(v1+v2)) <= 1.0e-12*(std::fabs(v1) + std::fabs(v2) + 1.0e-300),
                         qPrintable(QString("Element %1, mid-edge node %2: %3, ends %4 and %5").arg(i).arg(j).arg(vm).arg(v1).arg(v2)));
            }
            nChecked++;
        }
    }
    QVERIFY(nChecked > 0);
}

// Heat transfer.

constexpr double conductivity = 50.0;       // [W/(m*K)]
constexpr double heatDensity = 2.0e6;       // [W/m^3]

RModel buildHeatBar(uint elementOrder, bool lateralFaces = false)
{
    RMaterial material(RMaterial::Solid);
    material.setName("Steel");
    material.add(materialProperty(RMaterialProperty::ThermalConductivity,conductivity));
    material.add(materialProperty(RMaterialProperty::Density,7800.0));
    material.add(materialProperty(RMaterialProperty::HeatCapacity,500.0));
    material.add(materialProperty(RMaterialProperty::Emissivity,0.5));
    RModel model = buildBar(elementOrder,material,lateralFaces);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_HEAT));
    return model;
}

RBoundaryCondition temperatureBc(double temperature)
{
    RBoundaryCondition bc(R_BOUNDARY_CONDITION_TEMPERATURE);
    bc.getComponent(bc.findComponentPosition(R_VARIABLE_TEMPERATURE)).add(0.0,temperature);
    return bc;
}

// Stress analysis.

constexpr double elasticityModulus = 2.0e11;    // [Pa]
constexpr double density = 7800.0;              // [kg/m^3]
constexpr double acceleration = 1000.0;         // [m/s^2] along X

RModel buildStressBar(uint elementOrder)
{
    // No lateral contraction, so that stress is uniaxial and displacement depends on X only.
    RMaterial material(RMaterial::Solid);
    material.setName("Steel");
    material.add(materialProperty(RMaterialProperty::ModulusOfElasiticity,elasticityModulus));
    material.add(materialProperty(RMaterialProperty::PoissonRatio,0.0));
    material.add(materialProperty(RMaterialProperty::Density,density));
    material.add(materialProperty(RMaterialProperty::ThermalExpansionCoefficient,0.0));
    RModel model = buildBar(elementOrder,material);

    REnvironmentCondition gravity(R_ENVIRONMENT_CONDITION_G_ACCELERATION);
    gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_X)).add(0.0,acceleration);
    gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_Y)).add(0.0,0.0);
    gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_Z)).add(0.0,0.0);
    model.getVolume(0).addEnvironmentCondition(gravity);

    RBoundaryCondition fixedBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).add(0.0,0.0);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
    model.getSurface(leftSurface).addBoundaryCondition(fixedBc);

    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    return model;
}

// Darcy flow.

constexpr double permeability = 1.0e-11;    // [m^2]
constexpr double viscosity = 1.0e-3;        // [kg/(m*s)]

RBoundaryCondition pressureBc(double pressure)
{
    RBoundaryCondition bc(R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    bc.getComponent(bc.findComponentPosition(R_VARIABLE_PRESSURE)).add(0.0,pressure);
    return bc;
}

// Electrostatics.

RBoundaryCondition electricPotentialBc(double potential)
{
    RBoundaryCondition bc(R_BOUNDARY_CONDITION_ELECTRIC_POTENTIAL);
    bc.getComponent(bc.findComponentPosition(R_VARIABLE_ELECTRIC_POTENTIAL)).add(0.0,potential);
    return bc;
}

} // namespace

class TestSolverSecondOrder : public QObject
{
    Q_OBJECT

    private slots:

        //! Model conversion adds a shared node to the middle of each edge.
        void convertModel();

        //! Fixed temperatures at both ends give a linear profile, also in the middle of edges.
        void heatLinearProfile_data();
        void heatLinearProfile();

        //! Faces without a condition do not replace fixed temperatures on the edges they share
        //! with the ends by their default environment temperature.
        void heatWithFreeFaces_data();
        void heatWithFreeFaces();

        //! Convection at one end gives a linear profile too.
        void heatConvection_data();
        void heatConvection();

        //! Uniform heat source gives a parabolic profile, which second order elements represent exactly.
        void heatParabolicProfile();

        //! Body force along a clamped bar gives a parabolic displacement and a linear stress.
        void stressUnderBodyForce();

        //! Force on the end surface is distributed the same way by elements of both orders.
        void stressUnderSurfaceForce();

        //! Fundamental axial frequency of a fixed-free bar is closer to the exact one with second order elements.
        void modalAxialFrequency();

        //! Pressure difference drives a uniform Darcy flow.
        void potentialFlow_data();
        void potentialFlow();

        //! Electric potential between the ends of a conductor.
        void electrostatics_data();
        void electrostatics();

        //! Fluid flow is computed with first order elements, mid-edge nodes get interpolated values.
        void fluidUsesCornerNodes();

        //! Results of a solver computing with second order elements are not replaced
        //! by interpolation when another task of the same model does not support them.
        void coupledResultsAreKept();
};

void TestSolverSecondOrder::convertModel()
{
    RMaterial material(RMaterial::Solid);
    RModel model = buildBar(1,material,true);
    const uint nNodes = model.getNNodes();
    const uint nElements = model.getNElements();

    // Edges of a bar of Kuhn bricks: 5 + 7 per slice along X and across each slice.
    const uint nAdded = model.convertToSecondOrder();
    QCOMPARE(model.getNElements(),nElements);
    QCOMPARE(model.getNNodes(),nNodes + nAdded);
    QCOMPARE(model.getNElements(R_ELEMENT_TETRA2),6*nSlices);
    QCOMPARE(model.getNElements(R_ELEMENT_TRI2),uint(4 + 8*nSlices));
    QCOMPARE(model.findElementOrder(),uint(2));
    // Euler characteristic of a ball: nodes - edges + faces - cells = 1.
    const uint nCells = 6*nSlices;
    const uint nFaces = (4*nCells + 4 + 8*nSlices) / 2; // Boundary faces include the lateral ones.
    QCOMPARE(nAdded,nNodes + nFaces - nCells - 1);

    // A second conversion changes nothing.
    QCOMPARE(model.convertToSecondOrder(),uint(0));
}

void TestSolverSecondOrder::heatLinearProfile_data()
{
    QTest::addColumn<uint>("elementOrder");
    QTest::newRow("linear") << uint(1);
    QTest::newRow("quadratic") << uint(2);
}

void TestSolverSecondOrder::heatLinearProfile()
{
    QFETCH(uint,elementOrder);

    RModel model = buildHeatBar(elementOrder);
    model.getSurface(leftSurface).addBoundaryCondition(temperatureBc(400.0));
    model.getSurface(rightSurface).addBoundaryCondition(temperatureBc(300.0));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    verifyNodeValues(model,R_VARIABLE_TEMPERATURE,0,[](const RNode &node) { return 400.0 - 100.0*node.getX()/barLength; },1.0e-6);
}

void TestSolverSecondOrder::heatWithFreeFaces_data()
{
    QTest::addColumn<uint>("elementOrder");
    QTest::newRow("linear") << uint(1);
    QTest::newRow("quadratic") << uint(2);
}

void TestSolverSecondOrder::heatWithFreeFaces()
{
    QFETCH(uint,elementOrder);

    RModel model = buildHeatBar(elementOrder,true);
    QVERIFY(model.getSurface(lateralSurface).hasEnvironmentCondition(R_ENVIRONMENT_CONDITION_TEMPERATURE));
    model.getSurface(leftSurface).addBoundaryCondition(temperatureBc(400.0));
    model.getSurface(rightSurface).addBoundaryCondition(temperatureBc(300.0));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    verifyNodeValues(model,R_VARIABLE_TEMPERATURE,0,[](const RNode &node) { return 400.0 - 100.0*node.getX()/barLength; },1.0e-6);
}

void TestSolverSecondOrder::heatConvection_data()
{
    QTest::addColumn<uint>("elementOrder");
    QTest::newRow("linear") << uint(1);
    QTest::newRow("quadratic") << uint(2);
}

void TestSolverSecondOrder::heatConvection()
{
    QFETCH(uint,elementOrder);

    const double htc = 200.0;               // [W/(m^2*K)]
    const double fluidTemperature = 300.0;  // [K]

    RModel model = buildHeatBar(elementOrder);
    model.getSurface(leftSurface).addBoundaryCondition(temperatureBc(400.0));
    RBoundaryCondition convectionBc(R_BOUNDARY_CONDITION_CONVECTION_SIMPLE);
    convectionBc.getComponent(convectionBc.findComponentPosition(R_VARIABLE_CONVECTION_COEFFICIENT)).add(0.0,htc);
    convectionBc.getComponent(convectionBc.findComponentPosition(R_VARIABLE_FLUID_TEMPERATURE)).add(0.0,fluidTemperature);
    model.getSurface(rightSurface).addBoundaryCondition(convectionBc);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    // Conducted heat equals the convected one: k (T0 - TL) / L = h (TL - Tf).
    const double endTemperature = (conductivity*400.0/barLength + htc*fluidTemperature)/(conductivity/barLength + htc);
    auto expected = [endTemperature](const RNode &node) { return 400.0 + (endTemperature - 400.0)*node.getX()/barLength; };
    verifyNodeValues(model,R_VARIABLE_TEMPERATURE,0,expected,1.0e-6);
}

void TestSolverSecondOrder::heatParabolicProfile()
{
    RModel model = buildHeatBar(2);
    model.getSurface(leftSurface).addBoundaryCondition(temperatureBc(300.0));
    model.getSurface(rightSurface).addBoundaryCondition(temperatureBc(300.0));

    // The condition prescribes the total heat of the volume.
    RBoundaryCondition heatBc(R_BOUNDARY_CONDITION_HEAT);
    heatBc.getComponent(heatBc.findComponentPosition(R_VARIABLE_HEAT)).add(0.0,heatDensity*barLength*barSide*barSide);
    model.getVolume(0).addBoundaryCondition(heatBc);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    // T = T0 + q/(2k) x (L - x), 10 K in the middle.
    auto expected = [](const RNode &node)
    {
        return 300.0 + heatDensity/(2.0*conductivity)*node.getX()*(barLength - node.getX());
    };
    verifyNodeValues(model,R_VARIABLE_TEMPERATURE,0,expected,1.0e-6);
}

void TestSolverSecondOrder::stressUnderBodyForce()
{
    RModel model = buildStressBar(2);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    // u = rho a / E (L x - x^2 / 2), stress = rho a (L - x).
    const double scale = density*acceleration/elasticityModulus;
    const double maxDisplacement = scale*barLength*barLength/2.0;
    auto expected = [scale](const RNode &node)
    {
        return scale*(barLength*node.getX() - node.getX()*node.getX()/2.0);
    };
    verifyNodeValues(model,R_VARIABLE_DISPLACEMENT,0,expected,1.0e-6*maxDisplacement);
    verifyNodeValues(model,R_VARIABLE_DISPLACEMENT,1,[](const RNode &) { return 0.0; },1.0e-6*maxDisplacement);
    verifyNodeValues(model,R_VARIABLE_DISPLACEMENT,2,[](const RNode &) { return 0.0; },1.0e-6*maxDisplacement);

    // Stress of second order elements is found at nodes, it varies linearly along the bar.
    const double maxStress = density*acceleration*barLength;
    for (RVariableType type : {R_VARIABLE_STRESS_X,R_VARIABLE_STRESS_VON_MISES})
    {
        const uint position = model.findVariable(type);
        QVERIFY(position != RConstants::eod);
        QCOMPARE(model.getVariable(position).getApplyType(),R_VARIABLE_APPLY_NODE);
        QCOMPARE(model.getVariable(position).getNValues(),model.getNNodes());
        verifyNodeValues(model,type,0,[](const RNode &node) { return density*acceleration*(barLength - node.getX()); },1.0e-6*maxStress);
    }
    verifyNodeValues(model,R_VARIABLE_STRESS_Y,0,[](const RNode &) { return 0.0; },1.0e-6*maxStress);
    verifyNodeValues(model,R_VARIABLE_STRESS_XY,0,[](const RNode &) { return 0.0; },1.0e-6*maxStress);

    // First order elements keep stresses on elements.
    RModel linear = buildStressBar(1);
    QVERIFY2(runSolver(linear,solverError),qPrintable(solverError));
    QCOMPARE(linear.getVariable(linear.findVariable(R_VARIABLE_STRESS_X)).getApplyType(),R_VARIABLE_APPLY_ELEMENT);
}

void TestSolverSecondOrder::stressUnderSurfaceForce()
{
    // A uniform traction gives uniform strain, which elements of both orders represent exactly.
    std::vector<RModel> models;
    for (uint elementOrder : {1u,2u})
    {
        RModel model = buildStressBar(elementOrder);
        // No body force - the condition replaces the one of the stress bar.
        REnvironmentCondition gravity(R_ENVIRONMENT_CONDITION_G_ACCELERATION);
        gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_X)).add(0.0,0.0);
        gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_Y)).add(0.0,0.0);
        gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_Z)).add(0.0,0.0);
        model.getVolume(0).addEnvironmentCondition(gravity);

        RBoundaryCondition forceBc(R_BOUNDARY_CONDITION_FORCE);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_X)).add(0.0,1.0e4);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_Y)).add(0.0,0.0);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_Z)).add(0.0,0.0);
        model.getSurface(rightSurface).addBoundaryCondition(forceBc);

        QString solverError;
        QVERIFY2(runSolver(model,solverError),qPrintable(solverError));
        models.push_back(model);
    }

    // Displacement grows linearly from the clamped end, the second order mesh has the same one.
    const RModel &rLinear = models[0];
    const RModel &rQuadratic = models[1];
    const double tipDisplacement = nodeValue(rLinear,R_VARIABLE_DISPLACEMENT,0,nodeId(nSlices,0,0));
    QVERIFY(tipDisplacement > 0.0);
    auto expected = [tipDisplacement](const RNode &node) { return tipDisplacement*node.getX()/barLength; };
    verifyNodeValues(rLinear,R_VARIABLE_DISPLACEMENT,0,expected,1.0e-6*tipDisplacement);
    verifyNodeValues(rQuadratic,R_VARIABLE_DISPLACEMENT,0,expected,1.0e-6*tipDisplacement);
    verifyNodeValues(rQuadratic,R_VARIABLE_DISPLACEMENT,1,[](const RNode &) { return 0.0; },1.0e-6*tipDisplacement);
    verifyNodeValues(rQuadratic,R_VARIABLE_DISPLACEMENT,2,[](const RNode &) { return 0.0; },1.0e-6*tipDisplacement);
}

void TestSolverSecondOrder::modalAxialFrequency()
{
    const double expectedFrequency = std::sqrt(elasticityModulus/density)/(4.0*barLength);
    double errors[2];
    for (uint elementOrder : {1u,2u})
    {
        RModel model = buildStressBar(elementOrder);
        // Lateral motion is held, so that the fundamental mode is the axial one.
        RBoundaryCondition lateralBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
        lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).setEnabled(false);
        lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
        lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
        model.getVolume(0).addBoundaryCondition(lateralBc);
        model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS_MODAL));

        RModalSetup &modalSetup = model.getProblemSetup().getModalSetup();
        modalSetup.setMethod(R_MODAL_MULTIPLE_MODES);
        modalSetup.setNModesToExtract(2);
        modalSetup.setNIterations(300);
        modalSetup.setConvergenceValue(1.0e-12);

        QString solverError;
        QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

        // Modes are processed from the highest index down, the fundamental one is the last.
        const double frequency = modalSetup.getFrequency();
        QVERIFY2(std::isfinite(frequency) && frequency > 0.0,qPrintable(QString("Frequency = %1 Hz").arg(frequency)));
        errors[elementOrder-1] = std::fabs(frequency - expectedFrequency)/expectedFrequency;
    }
    QVERIFY2(errors[1] < 0.005,qPrintable(QString("Relative error of second order elements = %1").arg(errors[1])));
    QVERIFY2(errors[1] < 0.5*errors[0],qPrintable(QString("Relative errors: first order %1, second order %2").arg(errors[0]).arg(errors[1])));
}

void TestSolverSecondOrder::potentialFlow_data()
{
    QTest::addColumn<uint>("elementOrder");
    QTest::newRow("linear") << uint(1);
    QTest::newRow("quadratic") << uint(2);
}

void TestSolverSecondOrder::potentialFlow()
{
    QFETCH(uint,elementOrder);

    RMaterial material(RMaterial::Solid);
    material.setName("Sand");
    material.add(materialProperty(RMaterialProperty::PermeabilityToFluids,permeability));
    material.add(materialProperty(RMaterialProperty::DynamicViscosity,viscosity));
    material.add(materialProperty(RMaterialProperty::Density,1000.0));
    RModel model = buildBar(elementOrder,material);
    model.getSurface(leftSurface).addBoundaryCondition(pressureBc(1.0e5));
    model.getSurface(rightSurface).addBoundaryCondition(pressureBc(0.0));
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_POTENTIAL));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    verifyNodeValues(model,R_VARIABLE_PRESSURE,0,[](const RNode &node) { return 1.0e5*(1.0 - node.getX()/barLength); },1.0e-6*1.0e5);

    const double velocity = permeability/viscosity*1.0e5/barLength;
    for (uint i=0;i<model.getNElements();i++)
    {
        if (R_ELEMENT_TYPE_IS_VOLUME(model.getElement(i).getType()))
        {
            QVERIFY(std::fabs(elementValue(model,R_VARIABLE_VELOCITY,0,i) - velocity) < 1.0e-6*velocity);
        }
    }
}

void TestSolverSecondOrder::electrostatics_data()
{
    QTest::addColumn<uint>("elementOrder");
    QTest::newRow("linear") << uint(1);
    QTest::newRow("quadratic") << uint(2);
}

void TestSolverSecondOrder::electrostatics()
{
    QFETCH(uint,elementOrder);

    RMaterial material(RMaterial::Solid);
    material.setName("Copper");
    material.add(materialProperty(RMaterialProperty::Density,8960.0));
    material.add(materialProperty(RMaterialProperty::RelativePermittivity,1.0));
    material.add(materialProperty(RMaterialProperty::ElectricalConductivity,5.8e7));
    RModel model = buildBar(elementOrder,material);
    model.getSurface(leftSurface).addBoundaryCondition(electricPotentialBc(10.0));
    model.getSurface(rightSurface).addBoundaryCondition(electricPotentialBc(0.0));
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_ELECTROSTATICS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    verifyNodeValues(model,R_VARIABLE_ELECTRIC_POTENTIAL,0,[](const RNode &node) { return 10.0*(1.0 - node.getX()/barLength); },1.0e-8);
}

RModel buildFluidBar(uint elementOrder)
{
    RMaterial material(RMaterial::Liquid);
    material.setName("Water");
    material.add(materialProperty(RMaterialProperty::Density,1000.0));
    material.add(materialProperty(RMaterialProperty::DynamicViscosity,1.0e-3));
    RModel model = buildBar(elementOrder,material,true);

    RBoundaryCondition inflowBc(R_BOUNDARY_CONDITION_INFLOW_VELOCITY);
    inflowBc.getComponent(inflowBc.findComponentPosition(R_VARIABLE_VELOCITY)).add(0.0,0.01);
    model.getSurface(leftSurface).addBoundaryCondition(inflowBc);
    model.getSurface(rightSurface).addBoundaryCondition(pressureBc(0.0));
    model.getSurface(lateralSurface).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS));

    RProblemTaskItem taskTree;
    taskTree.setNIterations(10);
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID));
    model.setProblemTaskTree(taskTree);
    return model;
}

void TestSolverSecondOrder::fluidUsesCornerNodes()
{
    RModel linear = buildFluidBar(1);
    RModel quadratic = buildFluidBar(2);

    QString solverError;
    QVERIFY2(runSolver(linear,solverError),qPrintable(solverError));
    QVERIFY2(runSolver(quadratic,solverError),qPrintable(solverError));

    // The model keeps its second order elements.
    QCOMPARE(quadratic.getNElements(R_ELEMENT_TETRA2),6*nSlices);
    QCOMPARE(quadratic.getNElements(R_ELEMENT_TETRA1),uint(0));

    // Corner nodes are numbered as in the first order mesh and get the same results, up to
    // rounding: parallel assembly sums in an order which differs from run to run, even on one mesh.
    for (RVariableType type : {R_VARIABLE_VELOCITY,R_VARIABLE_PRESSURE})
    {
        const RVariable &rLinear = linear.getVariable(linear.findVariable(type));
        const RVariable &rQuadratic = quadratic.getVariable(quadratic.findVariable(type));
        QCOMPARE(rQuadratic.getNValues(),quadratic.getNNodes());
        double scale = 0.0;
        for (uint k=0;k<rLinear.getNVectors();k++)
        {
            scale = std::max(scale,std::max(std::fabs(rLinear.getMinValue(k)),std::fabs(rLinear.getMaxValue(k))));
        }
        QVERIFY(scale > 0.0);
        for (uint i=0;i<linear.getNNodes();i++)
        {
            for (uint k=0;k<rLinear.getNVectors();k++)
            {
                QVERIFY2(std::fabs(rQuadratic.getValue(k,i) - rLinear.getValue(k,i)) <= 1.0e-4*scale,
                         qPrintable(QString("%1 at node %2: %3, first order mesh %4").arg(RVariable::getName(type)).arg(i)
                                    .arg(rQuadratic.getValue(k,i)).arg(rLinear.getValue(k,i))));
            }
        }
    }

    // Nodes in the middle of edges are interpolated.
    verifyInterpolatedMidEdgeNodes(quadratic,R_VARIABLE_VELOCITY,3);
    verifyInterpolatedMidEdgeNodes(quadratic,R_VARIABLE_PRESSURE,1);
}

void TestSolverSecondOrder::coupledResultsAreKept()
{
    // Heat with second order elements, then electrostatics with second order elements too.
    // The second task produces other variables, temperature must keep its parabolic values.
    RMaterial material(RMaterial::Solid);
    material.setName("Copper");
    material.add(materialProperty(RMaterialProperty::ThermalConductivity,conductivity));
    material.add(materialProperty(RMaterialProperty::Density,7800.0));
    material.add(materialProperty(RMaterialProperty::HeatCapacity,500.0));
    material.add(materialProperty(RMaterialProperty::Emissivity,0.5));
    material.add(materialProperty(RMaterialProperty::RelativePermittivity,1.0));
    material.add(materialProperty(RMaterialProperty::ElectricalConductivity,5.8e7));
    RModel model = buildBar(2,material);
    model.getSurface(leftSurface).addBoundaryCondition(temperatureBc(300.0));
    model.getSurface(rightSurface).addBoundaryCondition(temperatureBc(300.0));
    RBoundaryCondition heatBc(R_BOUNDARY_CONDITION_HEAT);
    heatBc.getComponent(heatBc.findComponentPosition(R_VARIABLE_HEAT)).add(0.0,heatDensity*barLength*barSide*barSide);
    model.getVolume(0).addBoundaryCondition(heatBc);

    // Fluid flow does not support second order elements - a task which interpolates its own results only.
    RProblemTaskItem taskTree;
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_HEAT));
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID_PARTICLE));
    model.setProblemTaskTree(taskTree);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    auto expected = [](const RNode &node)
    {
        return 300.0 + heatDensity/(2.0*conductivity)*node.getX()*(barLength - node.getX());
    };
    verifyNodeValues(model,R_VARIABLE_TEMPERATURE,0,expected,1.0e-6);
}

QTEST_APPLESS_MAIN(TestSolverSecondOrder)
#include "tst_solver_second_order.moc"
