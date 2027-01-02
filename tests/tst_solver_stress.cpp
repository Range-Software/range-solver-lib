#include <QTest>

#include <cmath>

#include "rml_model.h"
#include "rsolver.h"

namespace
{

// Steel with a zero Poisson ratio, so that an axially loaded bar behaves
// exactly one dimensionally and can be compared against a closed form.
constexpr double elasticityModulus = 2.0e11; // [Pa]
constexpr double poissonRatio = 0.0;
constexpr double density = 8000.0;           // [kg/m^3]
constexpr double thermalExpansion = 0.0;     // [1/K]

constexpr double barLength = 2.0;            // [m]
constexpr double barSide = 0.1;              // [m]
constexpr double barArea = barSide * barSide;
constexpr uint   nSlices = 30;
constexpr double gravityAcceleration = -9.80665; // [m/s^2]

uint nodeId(uint i, uint j, uint k)
{
    return 4*i + 2*j + k;
}

void addTetrahedron(RModel &model, uint n1, uint n2, uint n3, uint n4)
{
    // Keep a positive signed volume, otherwise the Jacobian determinant and
    // with it the element stiffness comes out negative.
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
    model.addElement(element,true,0);
}

//! Build a fixed-free bar of tetrahedra along the x axis.
//!
//! The lateral degrees of freedom of the whole volume are removed with a
//! Displacement boundary condition whose X component is switched off, which
//! makes the bar a clean one dimensional problem and at the same time exercises
//! the per-component switch of an optional boundary condition.
RModel buildBar(double tipForce, bool lateralRestraint = true)
{
    RModel model;

    model.setNNodes(4*(nSlices+1));
    for (uint i=0;i<=nSlices;i++)
    {
        double x = barLength * double(i) / double(nSlices);
        for (uint j=0;j<2;j++)
        {
            for (uint k=0;k<2;k++)
            {
                model.getNode(nodeId(i,j,k)).set(x,double(j)*barSide,double(k)*barSide);
            }
        }
    }

    // Six tetrahedra per slice - a Kuhn decomposition of the brick.
    for (uint i=0;i<nSlices;i++)
    {
        uint v000 = nodeId(i,0,0);
        uint v001 = nodeId(i,0,1);
        uint v010 = nodeId(i,1,0);
        uint v011 = nodeId(i,1,1);
        uint v100 = nodeId(i+1,0,0);
        uint v101 = nodeId(i+1,0,1);
        uint v110 = nodeId(i+1,1,0);
        uint v111 = nodeId(i+1,1,1);

        addTetrahedron(model,v000,v100,v110,v111);
        addTetrahedron(model,v000,v110,v010,v111);
        addTetrahedron(model,v000,v010,v011,v111);
        addTetrahedron(model,v000,v011,v001,v111);
        addTetrahedron(model,v000,v001,v101,v111);
        addTetrahedron(model,v000,v101,v100,v111);
    }

    RMaterial material(RMaterial::Solid);
    material.setName("Steel");

    RMaterialProperty modulusProperty(RMaterialProperty::ModulusOfElasiticity);
    modulusProperty.add(293.15,elasticityModulus);
    material.add(modulusProperty);

    RMaterialProperty poissonProperty(RMaterialProperty::PoissonRatio);
    poissonProperty.add(293.15,poissonRatio);
    material.add(poissonProperty);

    RMaterialProperty densityProperty(RMaterialProperty::Density);
    densityProperty.add(293.15,density);
    material.add(densityProperty);

    RMaterialProperty expansionProperty(RMaterialProperty::ThermalExpansionCoefficient);
    expansionProperty.add(293.15,thermalExpansion);
    material.add(expansionProperty);

    RVolume &volume = model.getVolume(0);
    volume.setName("Bar");
    volume.setMaterial(material);

    // Lateral restraint - X switched off, Y and Z held at zero. It is left out
    // when a node of the model carries a local frame, because a globally phrased
    // constraint is read in that local frame and would over-constrain the node.
    if (lateralRestraint)
    {
        RBoundaryCondition lateralBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
        lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).setEnabled(false);
        lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
        lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
        volume.addBoundaryCondition(lateralBc);
    }

    // Fixed end - the four nodes at x = 0.
    for (uint j=0;j<2;j++)
    {
        for (uint k=0;k<2;k++)
        {
            RElement element(R_ELEMENT_POINT);
            element.setNodeId(0,nodeId(0,j,k));
            model.addElement(element,true,0);
        }
    }

    RPoint &fixedPoint = model.getPoint(0);
    fixedPoint.setName("Fixed end");
    fixedPoint.setVolume(0.0);

    RBoundaryCondition fixedBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).add(0.0,0.0);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
    fixedPoint.addBoundaryCondition(fixedBc);

    // Loaded end - the four nodes at x = L. The Force value is a total over the
    // entity, spread over its four point elements.
    for (uint j=0;j<2;j++)
    {
        for (uint k=0;k<2;k++)
        {
            RElement element(R_ELEMENT_POINT);
            element.setNodeId(0,nodeId(nSlices,j,k));
            model.addElement(element,true,1);
        }
    }

    RPoint &loadedPoint = model.getPoint(1);
    loadedPoint.setName("Free end");
    loadedPoint.setVolume(0.0);

    if (tipForce != 0.0)
    {
        RBoundaryCondition forceBc(R_BOUNDARY_CONDITION_FORCE);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_X)).add(0.0,tipForce);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_Y)).add(0.0,0.0);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_Z)).add(0.0,0.0);
        loadedPoint.addBoundaryCondition(forceBc);
    }

    model.getMatrixSolverConf(RMatrixSolverConf::CG).setNInnerIterations(500);
    model.getMatrixSolverConf(RMatrixSolverConf::CG).setNOuterIterations(5000);
    model.getMatrixSolverConf(RMatrixSolverConf::CG).setSolverCvgValue(1.0e-14);
    model.getMatrixSolverConf(RMatrixSolverConf::CG).setOutputFrequency(0);

    model.getTimeSolver().setEnabled(false);

    return model;
}

//! Build the same fixed-free bar out of truss elements.
//!
//! A truss has no lateral stiffness and no lateral mass, so the y and z degrees
//! of freedom are removed with a Displacement boundary condition on the line
//! entity that has its X component switched off.
RModel buildTruss(double tipForce)
{
    RModel model;

    model.setNNodes(nSlices+1);
    for (uint i=0;i<=nSlices;i++)
    {
        model.getNode(i).set(barLength*double(i)/double(nSlices),0.0,0.0);
    }

    for (uint i=0;i<nSlices;i++)
    {
        RElement element(R_ELEMENT_TRUSS1);
        element.setNodeId(0,i);
        element.setNodeId(1,i+1);
        model.addElement(element,true,0);
    }

    RMaterial material(RMaterial::Solid);
    material.setName("Steel");

    RMaterialProperty modulusProperty(RMaterialProperty::ModulusOfElasiticity);
    modulusProperty.add(293.15,elasticityModulus);
    material.add(modulusProperty);

    RMaterialProperty poissonProperty(RMaterialProperty::PoissonRatio);
    poissonProperty.add(293.15,poissonRatio);
    material.add(poissonProperty);

    RMaterialProperty densityProperty(RMaterialProperty::Density);
    densityProperty.add(293.15,density);
    material.add(densityProperty);

    RMaterialProperty expansionProperty(RMaterialProperty::ThermalExpansionCoefficient);
    expansionProperty.add(293.15,thermalExpansion);
    material.add(expansionProperty);

    RLine &line = model.getLine(0);
    line.setName("Bar");
    line.setCrossArea(barArea);
    line.setMaterial(material);

    RBoundaryCondition lateralBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).setEnabled(false);
    lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
    lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
    line.addBoundaryCondition(lateralBc);

    RElement fixedElement(R_ELEMENT_POINT);
    fixedElement.setNodeId(0,0);
    model.addElement(fixedElement,true,0);

    RPoint &fixedPoint = model.getPoint(0);
    fixedPoint.setName("Fixed end");
    fixedPoint.setVolume(0.0);

    RBoundaryCondition fixedBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).add(0.0,0.0);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
    fixedPoint.addBoundaryCondition(fixedBc);

    RElement loadedElement(R_ELEMENT_POINT);
    loadedElement.setNodeId(0,nSlices);
    model.addElement(loadedElement,true,1);

    RPoint &loadedPoint = model.getPoint(1);
    loadedPoint.setName("Free end");
    loadedPoint.setVolume(0.0);

    if (tipForce != 0.0)
    {
        RBoundaryCondition forceBc(R_BOUNDARY_CONDITION_FORCE);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_X)).add(0.0,tipForce);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_Y)).add(0.0,0.0);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_Z)).add(0.0,0.0);
        loadedPoint.addBoundaryCondition(forceBc);
    }

    model.getMatrixSolverConf(RMatrixSolverConf::CG).setNInnerIterations(500);
    model.getMatrixSolverConf(RMatrixSolverConf::CG).setNOuterIterations(5000);
    model.getMatrixSolverConf(RMatrixSolverConf::CG).setSolverCvgValue(1.0e-14);
    model.getMatrixSolverConf(RMatrixSolverConf::CG).setOutputFrequency(0);

    model.getTimeSolver().setEnabled(false);

    return model;
}

//! Build a fixed-free bar whose free end face carries a Roller displacement
//! oriented transversely to the bar.
//!
//! The end face normal points along x, so the boundary condition would restrain
//! the axial direction if the local frame were taken from the geometry. The
//! entered direction points along y, which restrains nothing that is not
//! already zero. The two cases give opposite answers, which is what makes this
//! a usable check of whether the entered direction is honoured.
//! The same bar as a thin strip of four node quadrilaterals in the XY plane,
//! barSide wide and stripThickness thick. Quadrilaterals have several
//! integration points, so the element matrices must be accumulated over them.
constexpr double stripThickness = 0.01; // [m]

RModel buildStrip(double tipForce)
{
    RModel model;

    model.setNNodes(2*(nSlices+1));
    for (uint i=0;i<=nSlices;i++)
    {
        double x = barLength * double(i) / double(nSlices);
        model.getNode(2*i+0).set(x,0.0,0.0);
        model.getNode(2*i+1).set(x,barSide,0.0);
    }

    for (uint i=0;i<nSlices;i++)
    {
        RElement element(R_ELEMENT_QUAD1);
        element.setNodeId(0,2*i+0);
        element.setNodeId(1,2*(i+1)+0);
        element.setNodeId(2,2*(i+1)+1);
        element.setNodeId(3,2*i+1);
        model.addElement(element,true,0);
    }

    RMaterial material(RMaterial::Solid);
    material.setName("Steel");

    RMaterialProperty modulusProperty(RMaterialProperty::ModulusOfElasiticity);
    modulusProperty.add(293.15,elasticityModulus);
    material.add(modulusProperty);

    RMaterialProperty poissonProperty(RMaterialProperty::PoissonRatio);
    poissonProperty.add(293.15,poissonRatio);
    material.add(poissonProperty);

    RMaterialProperty densityProperty(RMaterialProperty::Density);
    densityProperty.add(293.15,density);
    material.add(densityProperty);

    RMaterialProperty expansionProperty(RMaterialProperty::ThermalExpansionCoefficient);
    expansionProperty.add(293.15,thermalExpansion);
    material.add(expansionProperty);

    RSurface &surface = model.getSurface(0);
    surface.setName("Strip");
    surface.setThickness(stripThickness);
    surface.setMaterial(material);

    // Only the axial direction is free, which leaves the axial modes alone.
    RBoundaryCondition lateralBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).setEnabled(false);
    lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
    lateralBc.getComponent(lateralBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
    surface.addBoundaryCondition(lateralBc);

    for (uint j=0;j<2;j++)
    {
        RElement element(R_ELEMENT_POINT);
        element.setNodeId(0,j);
        model.addElement(element,true,0);
    }

    RPoint &fixedPoint = model.getPoint(0);
    fixedPoint.setName("Fixed end");
    fixedPoint.setVolume(0.0);

    RBoundaryCondition fixedBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).add(0.0,0.0);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
    fixedBc.getComponent(fixedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
    fixedPoint.addBoundaryCondition(fixedBc);

    for (uint j=0;j<2;j++)
    {
        RElement element(R_ELEMENT_POINT);
        element.setNodeId(0,2*nSlices+j);
        model.addElement(element,true,1);
    }

    RPoint &loadedPoint = model.getPoint(1);
    loadedPoint.setName("Free end");
    loadedPoint.setVolume(0.0);

    if (tipForce != 0.0)
    {
        RBoundaryCondition forceBc(R_BOUNDARY_CONDITION_FORCE);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_X)).add(0.0,tipForce);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_Y)).add(0.0,0.0);
        forceBc.getComponent(forceBc.findComponentPosition(R_VARIABLE_FORCE_Z)).add(0.0,0.0);
        loadedPoint.addBoundaryCondition(forceBc);
    }

    return model;
}

RModel buildBarWithRoller(double tipForce, bool useEnteredDirection, bool atRoot, const RR3Vector &direction, bool lateralRestraint)
{
    RModel model = buildBar(tipForce,lateralRestraint);

    // Two triangles covering one end face.
    uint slice = atRoot ? 0 : nSlices;
    uint n00 = nodeId(slice,0,0);
    uint n01 = nodeId(slice,0,1);
    uint n10 = nodeId(slice,1,0);
    uint n11 = nodeId(slice,1,1);

    RElement t1(R_ELEMENT_TRI1);
    t1.setNodeId(0,n00);
    t1.setNodeId(1,n10);
    t1.setNodeId(2,n11);
    model.addElement(t1,true,0);

    RElement t2(R_ELEMENT_TRI1);
    t2.setNodeId(0,n00);
    t2.setNodeId(1,n11);
    t2.setNodeId(2,n01);
    model.addElement(t2,true,0);

    RSurface &surface = model.getSurface(0);
    surface.setName("End face");
    surface.setThickness(0.0);

    RBoundaryCondition rollerBc(R_BOUNDARY_CONDITION_DISPLACEMENT_ROLLER);
    rollerBc.getComponent(rollerBc.findComponentPosition(R_VARIABLE_DISPLACEMENT)).add(0.0,0.0);
    rollerBc.setExplicitLocalDirection(useEnteredDirection);
    rollerBc.setLocalDirection(direction);
    surface.addBoundaryCondition(rollerBc);

    return model;
}

//! Build a bar loaded by its own weight, with a roller on a mid span cross
//! section whose local direction is tilted away from every global axis.
//!
//! The rotated nodes keep two free degrees of freedom and sit on elements which
//! carry a body force, which is the only situation in which the rotation of the
//! element load vector is visible at all.
RModel buildBarUnderGravity()
{
    RModel model = buildBar(0.0,false);

    REnvironmentCondition gravity(R_ENVIRONMENT_CONDITION_G_ACCELERATION);
    gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_X)).add(0.0,0.0);
    gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_Y)).add(0.0,0.0);
    gravity.getComponent(gravity.findComponentPosition(R_VARIABLE_G_ACCELERATION_Z)).add(0.0,gravityAcceleration);
    model.getVolume(0).addEnvironmentCondition(gravity);

    return model;
}

RModel buildBarUnderGravityWithTiltedRoller()
{
    RModel model = buildBarUnderGravity();

    // Two triangles across the bar at mid span.
    uint slice = nSlices/2;
    uint n00 = nodeId(slice,0,0);
    uint n01 = nodeId(slice,0,1);
    uint n10 = nodeId(slice,1,0);
    uint n11 = nodeId(slice,1,1);

    RElement t1(R_ELEMENT_TRI1);
    t1.setNodeId(0,n00);
    t1.setNodeId(1,n10);
    t1.setNodeId(2,n11);
    model.addElement(t1,true,0);

    RElement t2(R_ELEMENT_TRI1);
    t2.setNodeId(0,n00);
    t2.setNodeId(1,n11);
    t2.setNodeId(2,n01);
    model.addElement(t2,true,0);

    RSurface &surface = model.getSurface(0);
    surface.setName("Mid span");
    surface.setThickness(0.0);

    // A tilted direction, so that the rotation matrix is genuinely
    // non-symmetric - an axis aligned one would hide a transposed transform.
    RBoundaryCondition rollerBc(R_BOUNDARY_CONDITION_DISPLACEMENT_ROLLER);
    rollerBc.getComponent(rollerBc.findComponentPosition(R_VARIABLE_DISPLACEMENT)).add(0.0,0.0);
    rollerBc.setExplicitLocalDirection(true);
    rollerBc.setLocalDirection(RR3Vector(1.0,1.0,1.0));
    surface.addBoundaryCondition(rollerBc);

    return model;
}

//! Run the solver, turning a solver error into a readable test failure.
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

double nodeValue(const RModel &model, RVariableType variableType, uint vectorPosition, uint nodeID)
{
    uint position = model.findVariable(variableType);
    if (position == RConstants::eod)
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return model.getVariable(position).getValue(vectorPosition,nodeID);
}

double elementValue(const RModel &model, RVariableType variableType, uint elementID)
{
    uint position = model.findVariable(variableType);
    if (position == RConstants::eod)
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return model.getVariable(position).getValue(0,elementID);
}

//! Find the support reaction stored in the model for the given entity.
bool findSupportReaction(const RModel &model, REntityGroupType entityType, const QString &name, RR3Vector &force)
{
    for (const RSupportReaction &supportReaction : model.getSupportReactions())
    {
        if (supportReaction.getEntityType() == entityType && supportReaction.getName() == name)
        {
            force = supportReaction.getForce();
            return true;
        }
    }
    return false;
}

//! Sum of all support reactions stored in the model.
RR3Vector totalSupportReaction(const RModel &model)
{
    RR3Vector total(0.0,0.0,0.0);
    for (const RSupportReaction &supportReaction : model.getSupportReactions())
    {
        for (uint c=0;c<3;c++)
        {
            total[c] += supportReaction.getForce()[c];
        }
    }
    return total;
}

QString forceToString(const RR3Vector &f)
{
    return QString("(%1, %2, %3)").arg(f[0]).arg(f[1]).arg(f[2]);
}

}

class TestSolverStress : public QObject
{
    Q_OBJECT

private slots:

    void staticAxialBar();
    void vonMisesMatchesComponents();
    void modalAxialBar();
    void staticTrussBar();
    void modalTrussBar();
    void surfaceConstraintUsesEnteredDirection();
    void surfaceConstraintFallsBackToTheNormal();
    void explicitDirectionMatchingTheNormalAgrees();
    void reactionsBalanceGravityWithTiltedRoller();
    void prescribedDisplacementIsAppliedInLocalFrame();
    void contradictingConstraintsAreReported();
    void dynamicBarUnderSuddenLoad_data();
    void dynamicBarUnderSuddenLoad();
    void dynamicRepeatedSolveAdvancesOneTimeStep_data();
    void dynamicRepeatedSolveAdvancesOneTimeStep();
    void dampedBarSettlesToStatic();
    void quasiStaticTransientIsStatic();
    void initialVelocityMovesFreeEnd();
    void dynamicResultsAreStored();
    void staticStripScalesWithThickness();
    void modalStripAxialFrequency();
    void heatedBarExpandsFreely();
    void heatedClampedBarIsCompressed();
    void hydrostaticStressHasNoVonMisesStress();
    void heatedStripExpandsInPlaneStrain();
    void heatedTrussExpandsFreely();
    void supportReactionsBalanceTipForce();
    void supportReactionsOfClampedHeatedBar();
    void supportReactionsBalanceGravityWithTiltedRoller();
};

namespace
{

constexpr double heatedExpansion = 1.2e-5; // [1/K]
constexpr double heatedTemperatureRise = 100.0; // [K]

//! Give the entity a thermally expanding steel and heat it by
//! heatedTemperatureRise above its stress-free reference temperature. Without
//! a heat solver the body sits at the initial temperature of the variable.
void heatEntity(RElementGroup &group, double poisson)
{
    RMaterial material(RMaterial::Solid);
    material.setName("Steel");

    RMaterialProperty modulusProperty(RMaterialProperty::ModulusOfElasiticity);
    modulusProperty.add(293.15,elasticityModulus);
    material.add(modulusProperty);

    RMaterialProperty poissonProperty(RMaterialProperty::PoissonRatio);
    poissonProperty.add(293.15,poisson);
    material.add(poissonProperty);

    RMaterialProperty densityProperty(RMaterialProperty::Density);
    densityProperty.add(293.15,density);
    material.add(densityProperty);

    RMaterialProperty expansionProperty(RMaterialProperty::ThermalExpansionCoefficient);
    expansionProperty.add(293.15,heatedExpansion);
    material.add(expansionProperty);

    group.setMaterial(material);

    REnvironmentCondition referenceTemperature(R_ENVIRONMENT_CONDITION_TEMPERATURE);
    referenceTemperature.getComponent(referenceTemperature.findComponentPosition(R_VARIABLE_TEMPERATURE))
            .add(0.0,RVariable::getInitValue(R_VARIABLE_TEMPERATURE)-heatedTemperatureRise);
    group.addEnvironmentCondition(referenceTemperature);
}

//! Sum of the axial nodal force over the fixed end nodes.
double rootAxialForce(const RModel &model, const std::vector<uint> &rootNodes)
{
    double f = 0.0;
    for (uint node : rootNodes)
    {
        f += nodeValue(model,R_VARIABLE_FORCE,0,node);
    }
    return f;
}

}

//! A bar held laterally but free to grow axially. It lengthens by
//! alpha*dT*L without axial stress, the lateral restraint carries -E*alpha*dT
//! (zero Poisson ratio), and the fixed end takes no axial reaction.
void TestSolverStress::heatedBarExpandsFreely()
{
    RModel model = buildBar(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    heatEntity(model.getVolume(0),0.0);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    const double thermalStress = elasticityModulus * heatedExpansion * heatedTemperatureRise;

    double expected = heatedExpansion * heatedTemperatureRise * barLength;
    double tip = 0.0;
    for (uint j=0;j<2;j++)
    {
        for (uint k=0;k<2;k++)
        {
            tip += 0.25 * nodeValue(model,R_VARIABLE_DISPLACEMENT,0,nodeId(nSlices,j,k));
        }
    }
    QVERIFY2(std::fabs(tip-expected) < 0.01*expected,
             qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tip).arg(expected)));

    for (uint i=0;i<model.getNVolumes();i++)
    {
        const RVolume &volume = model.getVolume(i);
        for (uint j=0;j<volume.size();j++)
        {
            uint e = volume.get(j);
            double sxx = elementValue(model,R_VARIABLE_STRESS_X,e);
            double syy = elementValue(model,R_VARIABLE_STRESS_Y,e);
            double szz = elementValue(model,R_VARIABLE_STRESS_Z,e);
            QVERIFY2(std::fabs(sxx) < 0.01*thermalStress,
                     qPrintable(QString("Element %1: axial stress = %2 Pa, expected 0 Pa").arg(e).arg(sxx)));
            QVERIFY2(std::fabs(syy+thermalStress) < 0.01*thermalStress && std::fabs(szz+thermalStress) < 0.01*thermalStress,
                     qPrintable(QString("Element %1: lateral stress = (%2, %3) Pa, expected %4 Pa").arg(e).arg(syy).arg(szz).arg(-thermalStress)));
        }
    }

    double reaction = rootAxialForce(model,{nodeId(0,0,0),nodeId(0,0,1),nodeId(0,1,0),nodeId(0,1,1)});
    double freeForce = thermalStress * barArea;
    QVERIFY2(std::fabs(reaction) < 0.01*freeForce,
             qPrintable(QString("Axial reaction = %1 N, expected 0 N").arg(reaction)));
}

//! The same bar held axially at both ends does not move and carries the full
//! thermal stress -E*alpha*dT in every direction, balanced by the reactions.
void TestSolverStress::heatedClampedBarIsCompressed()
{
    RModel model = buildBar(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    heatEntity(model.getVolume(0),0.0);

    RBoundaryCondition axialBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    axialBc.getComponent(axialBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).add(0.0,0.0);
    axialBc.getComponent(axialBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
    axialBc.getComponent(axialBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
    model.getPoint(1).addBoundaryCondition(axialBc);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    const double thermalStress = elasticityModulus * heatedExpansion * heatedTemperatureRise;

    const RVolume &volume = model.getVolume(0);
    for (uint j=0;j<volume.size();j++)
    {
        uint e = volume.get(j);
        for (RVariableType type : {R_VARIABLE_STRESS_X,R_VARIABLE_STRESS_Y,R_VARIABLE_STRESS_Z})
        {
            double s = elementValue(model,type,e);
            QVERIFY2(std::fabs(s+thermalStress) < 0.01*thermalStress,
                     qPrintable(QString("Element %1: stress = %2 Pa, expected %3 Pa").arg(e).arg(s).arg(-thermalStress)));
        }
    }

    // The support pushes the bar back with E*alpha*dT*A at each end.
    double reaction = rootAxialForce(model,{nodeId(0,0,0),nodeId(0,0,1),nodeId(0,1,0),nodeId(0,1,1)});
    double expectedReaction = thermalStress * barArea;
    QVERIFY2(std::fabs(reaction-expectedReaction) < 0.01*std::fabs(expectedReaction),
             qPrintable(QString("Axial reaction = %1 N, expected %2 N").arg(reaction).arg(expectedReaction)));
}

//! Stress of the heated bar held in all directions is the same in all of them.
//! Von Mises and normal stress are then zero within rounding errors. They must be
//! numbers in every element, not a square root of a negative rounding error.
void TestSolverStress::hydrostaticStressHasNoVonMisesStress()
{
    RModel model = buildBar(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    heatEntity(model.getVolume(0),0.0);

    RBoundaryCondition axialBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    axialBc.getComponent(axialBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).add(0.0,0.0);
    axialBc.getComponent(axialBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
    axialBc.getComponent(axialBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
    model.getPoint(1).addBoundaryCondition(axialBc);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    const double thermalStress = elasticityModulus * heatedExpansion * heatedTemperatureRise;

    const RVolume &volume = model.getVolume(0);
    for (uint j=0;j<volume.size();j++)
    {
        uint e = volume.get(j);
        for (RVariableType type : {R_VARIABLE_STRESS_VON_MISES,R_VARIABLE_STRESS_NORMAL})
        {
            // The comparison is false also for a value which is not a number.
            double s = elementValue(model,type,e);
            QVERIFY2(std::fabs(s) < 1.0e-6*thermalStress,
                     qPrintable(QString("Element %1: %2 = %3 Pa, expected 0 Pa").arg(e).arg(RVariable::getName(type)).arg(s)));
        }
    }
}

//! A strip of surface elements is plane strain. Held across its width and
//! free along its length it grows by (1+v)/(1-v)*alpha*dT*L with no axial
//! stress - with a non-zero Poisson ratio this checks the plane strain thermal
//! strain (1+v)*alpha*dT.
void TestSolverStress::heatedStripExpandsInPlaneStrain()
{
    const double poisson = 0.3;

    RModel model = buildStrip(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    heatEntity(model.getSurface(0),poisson);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double expected = (1.0 + poisson) / (1.0 - poisson) * heatedExpansion * heatedTemperatureRise * barLength;
    for (uint j=0;j<2;j++)
    {
        double tip = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,2*nSlices+j);
        QVERIFY2(std::fabs(tip-expected) < 0.01*expected,
                 qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tip).arg(expected)));
    }

    const double thermalStress = elasticityModulus * heatedExpansion * heatedTemperatureRise;
    const RSurface &surface = model.getSurface(0);
    for (uint j=0;j<surface.size();j++)
    {
        uint e = surface.get(j);
        double sxx = elementValue(model,R_VARIABLE_STRESS_X,e);
        QVERIFY2(std::fabs(sxx) < 0.01*thermalStress,
                 qPrintable(QString("Element %1: axial stress = %2 Pa, expected 0 Pa").arg(e).arg(sxx)));
    }

    double reaction = rootAxialForce(model,{0,1});
    QVERIFY2(std::fabs(reaction) < 0.01*thermalStress*barSide*stripThickness,
             qPrintable(QString("Axial reaction = %1 N, expected 0 N").arg(reaction)));
}

//! A heated truss grows by alpha*dT*L, without stress and without reaction.
void TestSolverStress::heatedTrussExpandsFreely()
{
    RModel model = buildTruss(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    heatEntity(model.getLine(0),0.0);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double expected = heatedExpansion * heatedTemperatureRise * barLength;
    double tip = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,nSlices);
    QVERIFY2(std::fabs(tip-expected) < 0.01*expected,
             qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tip).arg(expected)));

    const double thermalStress = elasticityModulus * heatedExpansion * heatedTemperatureRise;
    for (uint i=0;i<nSlices;i++)
    {
        double s = elementValue(model,R_VARIABLE_STRESS_NORMAL,i);
        QVERIFY2(std::fabs(s) < 0.01*thermalStress,
                 qPrintable(QString("Element %1: axial stress = %2 Pa, expected 0 Pa").arg(i).arg(s)));
    }

    double reaction = rootAxialForce(model,{0});
    QVERIFY2(std::fabs(reaction) < 0.01*thermalStress*barArea,
             qPrintable(QString("Axial reaction = %1 N, expected 0 N").arg(reaction)));
}

//! A strip of quadrilaterals under an axial tip force stretches by
//! F*L/(E*t*w). The stiffness must carry the thickness and the contribution of
//! every integration point. The force display range must come from the force.
void TestSolverStress::staticStripScalesWithThickness()
{
    const double tipForce = 1000.0; // [N]

    RModel model = buildStrip(tipForce);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double expectedDisplacement = tipForce * barLength / (elasticityModulus * stripThickness * barSide);
    for (uint j=0;j<2;j++)
    {
        double tipDisplacement = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,2*nSlices+j);
        QVERIFY2(std::fabs(tipDisplacement-expectedDisplacement) < 0.02*expectedDisplacement,
                 qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tipDisplacement).arg(expectedDisplacement)));
    }

    const RVariable &force = model.getVariable(model.findVariable(R_VARIABLE_FORCE));
    double maxForceDisplay = force.getVariableData().getMaxDisplayValue();
    QVERIFY2(maxForceDisplay > 0.1*tipForce,
             qPrintable(QString("Force display maximum = %1 N, expected the order of %2 N").arg(maxForceDisplay).arg(tipForce)));
}

//! The axial modes of the strip are those of the bar, c/(4*L). This checks the
//! surface mass and stiffness together.
void TestSolverStress::modalStripAxialFrequency()
{
    RModel model = buildStrip(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS_MODAL));

    RModalSetup &modalSetup = model.getProblemSetup().getModalSetup();
    modalSetup.setMethod(R_MODAL_MULTIPLE_MODES);
    modalSetup.setNModesToExtract(3);
    modalSetup.setNIterations(300);
    modalSetup.setConvergenceValue(1.0e-12);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double expectedFrequency = std::sqrt(elasticityModulus/density) / (4.0 * barLength);
    double frequency = modalSetup.getFrequency();

    QVERIFY2(std::fabs(frequency-expectedFrequency) < 0.02*expectedFrequency,
             qPrintable(QString("Fundamental frequency = %1 Hz, expected %2 Hz").arg(frequency).arg(expectedFrequency)));
}

namespace
{

//! Axial wave speed of the bar.
double barWaveSpeed()
{
    return std::sqrt(elasticityModulus/density);
}

//! Enable time stepping - nTimeSteps steps of size dt.
void setTransient(RModel &model, uint nTimeSteps, double dt)
{
    RTimeSolver &timeSolver = model.getTimeSolver();
    timeSolver.setEnabled(true);
    timeSolver.setTimes(RTimeSolver::findTimesVector(nTimeSteps,0.0,dt));
    timeSolver.setInputNTimeSteps(nTimeSteps);
    timeSolver.setInputStartTime(0.0);
    timeSolver.setInputTimeStepSize(dt);
    timeSolver.setOutputFrequency(0);
}

//! Mean axial displacement of the four free end nodes.
double tipDisplacement(const RModel &model)
{
    double u = 0.0;
    for (uint j=0;j<2;j++)
    {
        for (uint k=0;k<2;k++)
        {
            u += nodeValue(model,R_VARIABLE_DISPLACEMENT,0,nodeId(nSlices,j,k));
        }
    }
    return u / 4.0;
}

//! Run a suddenly loaded bar from rest until the given time.
bool runSuddenlyLoadedBar(double endTime, uint nTimeSteps, double hhtAlpha, bool lumpedMass, double &tip, QString &solverError)
{
    const double tipForce = 1000.0; // [N]

    RModel model = buildBar(tipForce);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    setTransient(model,nTimeSteps,endTime/double(nTimeSteps));

    RStressSetup &stressSetup = model.getProblemSetup().getStressSetup();
    stressSetup.setTransientType(R_STRESS_TRANSIENT_DYNAMIC);
    stressSetup.setHhtAlpha(hhtAlpha);
    stressSetup.setLumpedMass(lumpedMass);

    if (!runSolver(model,solverError))
    {
        return false;
    }
    tip = tipDisplacement(model);
    return true;
}

}

//! A fixed-free bar loaded suddenly at its free end. The stress wave runs to the
//! root and back, so the free end moves linearly to twice the static deflection
//! at t = 2L/c and back to zero at t = 4L/c, the fundamental period.
void TestSolverStress::dynamicBarUnderSuddenLoad_data()
{
    QTest::addColumn<double>("hhtAlpha");
    QTest::addColumn<bool>("lumpedMass");

    QTest::newRow("Newmark") << 0.0 << false;
    QTest::newRow("HHT") << -0.1 << false;
    QTest::newRow("Lumped mass") << 0.0 << true;
}

void TestSolverStress::dynamicBarUnderSuddenLoad()
{
    QFETCH(double,hhtAlpha);
    QFETCH(bool,lumpedMass);

    const double tipForce = 1000.0; // [N]
    const double staticDisplacement = tipForce * barLength / (elasticityModulus * barArea);
    const double halfPeriod = 2.0 * barLength / barWaveSpeed();
    const uint nStepsPerHalfPeriod = 100;

    QString solverError;
    double tip = 0.0;

    QVERIFY2(runSuddenlyLoadedBar(halfPeriod,nStepsPerHalfPeriod,hhtAlpha,lumpedMass,tip,solverError),qPrintable(solverError));
    QVERIFY2(std::fabs(tip-2.0*staticDisplacement) < 0.1*staticDisplacement,
             qPrintable(QString("Tip displacement at t = 2L/c is %1 m, expected %2 m").arg(tip).arg(2.0*staticDisplacement)));

    QVERIFY2(runSuddenlyLoadedBar(2.0*halfPeriod,2*nStepsPerHalfPeriod,hhtAlpha,lumpedMass,tip,solverError),qPrintable(solverError));
    QVERIFY2(std::fabs(tip) < 0.1*staticDisplacement,
             qPrintable(QString("Tip displacement at t = 4L/c is %1 m, expected 0 m").arg(tip)));
}

//! A task can be solved several times in one time step, as a part of an iterated
//! task group. The result must be the same as with one solve per time step.
void TestSolverStress::dynamicRepeatedSolveAdvancesOneTimeStep_data()
{
    QTest::addColumn<double>("hhtAlpha");

    QTest::newRow("Newmark") << 0.0;
    QTest::newRow("HHT") << -0.1;
}

void TestSolverStress::dynamicRepeatedSolveAdvancesOneTimeStep()
{
    QFETCH(double,hhtAlpha);

    const std::vector<RVariableType> variableTypes = { R_VARIABLE_DISPLACEMENT,
                                                       R_VARIABLE_STRUCTURAL_VELOCITY,
                                                       R_VARIABLE_STRUCTURAL_ACCELERATION };
    const double halfPeriod = 2.0 * barLength / barWaveSpeed();

    std::vector<std::vector<double>> results;
    for (uint nSolves : { 1, 3 })
    {
        RModel model = buildBar(1000.0);
        RProblemTaskItem group;
        for (uint i=0;i<nSolves;i++)
        {
            group.addChild(RProblemTaskItem(R_PROBLEM_STRESS));
        }
        model.setProblemTaskTree(group);
        setTransient(model,20,0.4*halfPeriod/20.0);

        RStressSetup &stressSetup = model.getProblemSetup().getStressSetup();
        stressSetup.setTransientType(R_STRESS_TRANSIENT_DYNAMIC);
        stressSetup.setHhtAlpha(hhtAlpha);

        QString solverError;
        QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

        std::vector<double> values;
        for (RVariableType variableType : variableTypes)
        {
            for (uint i=0;i<model.getNNodes();i++)
            {
                values.push_back(nodeValue(model,variableType,0,i));
            }
        }
        results.push_back(values);
    }

    uint nn = uint(results[0].size() / variableTypes.size());
    for (uint v=0;v<variableTypes.size();v++)
    {
        double scale = 0.0;
        for (uint i=0;i<nn;i++)
        {
            scale = std::max(scale,std::fabs(results[0][v*nn+i]));
        }
        QVERIFY(scale > 0.0);
        for (uint i=0;i<nn;i++)
        {
            double one = results[0][v*nn+i];
            double three = results[1][v*nn+i];
            QVERIFY2(std::fabs(one - three) <= 1.0e-6 * scale,
                     qPrintable(QString("%1, node %2: %3 with one solve per time step, %4 with three")
                                .arg(RVariable::getName(variableTypes[v])).arg(i).arg(one).arg(three)));
        }
    }
}

//! Strong Rayleigh mass damping removes the vibration, so the suddenly loaded
//! bar comes to rest at the static deflection.
void TestSolverStress::dampedBarSettlesToStatic()
{
    const double tipForce = 1000.0; // [N]
    const double staticDisplacement = tipForce * barLength / (elasticityModulus * barArea);
    const double period = 4.0 * barLength / barWaveSpeed();
    const double omega = 2.0 * M_PI / period;

    RModel model = buildBar(tipForce);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    setTransient(model,200,10.0*period/200.0);

    // Damping ratio 0.5 in the fundamental mode, more in the higher ones.
    RMaterial material = model.getVolume(0).getMaterial();
    RMaterialProperty dampingProperty(RMaterialProperty::RayleighMassDamping);
    dampingProperty.add(293.15,2.0*0.5*omega);
    material.add(dampingProperty);
    RMaterialProperty stiffnessDampingProperty(RMaterialProperty::RayleighStiffnessDamping);
    stiffnessDampingProperty.add(293.15,0.01/omega);
    material.add(stiffnessDampingProperty);
    model.getVolume(0).setMaterial(material);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double tip = tipDisplacement(model);
    QVERIFY2(std::fabs(tip-staticDisplacement) < 0.01*staticDisplacement,
             qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tip).arg(staticDisplacement)));
}

//! The quasi-static transient analysis neglects inertia, so every time step is
//! the static solution for the load at that time.
void TestSolverStress::quasiStaticTransientIsStatic()
{
    const double tipForce = 1000.0; // [N]
    const double staticDisplacement = tipForce * barLength / (elasticityModulus * barArea);

    RModel model = buildBar(tipForce);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    setTransient(model,3,1.0e-6);
    model.getProblemSetup().getStressSetup().setTransientType(R_STRESS_TRANSIENT_QUASI_STATIC);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double tip = tipDisplacement(model);
    QVERIFY2(std::fabs(tip-staticDisplacement) < 0.02*staticDisplacement,
             qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tip).arg(staticDisplacement)));
    QVERIFY2(model.findVariable(R_VARIABLE_STRUCTURAL_VELOCITY) == RConstants::eod,
             "Quasi-static analysis must not produce a velocity");
}

//! An unloaded bar given a uniform initial velocity. The free end moves with
//! that velocity until the wave from the fixed root reaches it at t = L/c.
void TestSolverStress::initialVelocityMovesFreeEnd()
{
    const double initialVelocity = 0.1; // [m/s]
    const double endTime = 0.5 * barLength / barWaveSpeed();

    RModel model = buildBar(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    setTransient(model,50,endTime/50.0);

    RInitialCondition velocityIc(R_INITIAL_CONDITION_STRUCTURAL_VELOCITY);
    velocityIc.getComponent(velocityIc.findComponentPosition(R_VARIABLE_STRUCTURAL_VELOCITY_X)).add(0.0,initialVelocity);
    velocityIc.getComponent(velocityIc.findComponentPosition(R_VARIABLE_STRUCTURAL_VELOCITY_Y)).add(0.0,0.0);
    velocityIc.getComponent(velocityIc.findComponentPosition(R_VARIABLE_STRUCTURAL_VELOCITY_Z)).add(0.0,0.0);
    model.getVolume(0).addInitialCondition(velocityIc);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double expected = initialVelocity * endTime;
    double tip = tipDisplacement(model);
    QVERIFY2(std::fabs(tip-expected) < 0.05*expected,
             qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tip).arg(expected)));

    double tipVelocity = nodeValue(model,R_VARIABLE_STRUCTURAL_VELOCITY,0,nodeId(nSlices,0,0));
    QVERIFY2(std::fabs(tipVelocity-initialVelocity) < 0.05*initialVelocity,
             qPrintable(QString("Tip velocity = %1 m/s, expected %2 m/s").arg(tipVelocity).arg(initialVelocity)));
}

//! Dynamic analysis stores velocity and acceleration, and the velocity of the
//! fixed end stays zero.
void TestSolverStress::dynamicResultsAreStored()
{
    const double halfPeriod = 2.0 * barLength / barWaveSpeed();

    RModel model = buildBar(1000.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    setTransient(model,10,0.1*halfPeriod/10.0);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    QVERIFY(model.findVariable(R_VARIABLE_STRUCTURAL_VELOCITY) != RConstants::eod);
    QVERIFY(model.findVariable(R_VARIABLE_STRUCTURAL_ACCELERATION) != RConstants::eod);

    for (uint c=0;c<3;c++)
    {
        QCOMPARE(nodeValue(model,R_VARIABLE_STRUCTURAL_VELOCITY,c,nodeId(0,0,0)),0.0);
    }
    QVERIFY(nodeValue(model,R_VARIABLE_STRUCTURAL_VELOCITY,0,nodeId(nSlices,0,0)) > 0.0);
}

//! A fixed-free bar under an axial tip force stretches by F*L/(E*A) and carries
//! a uniform axial stress F/A.
void TestSolverStress::staticAxialBar()
{
    const double tipForce = 1000.0; // [N]

    RModel model = buildBar(tipForce);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    // Switching the X component off must leave the axial direction free.
    double expectedDisplacement = tipForce * barLength / (elasticityModulus * barArea);
    for (uint j=0;j<2;j++)
    {
        for (uint k=0;k<2;k++)
        {
            double tipDisplacement = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,nodeId(nSlices,j,k));
            QVERIFY2(std::fabs(tipDisplacement-expectedDisplacement) < 0.02*expectedDisplacement,
                     qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tipDisplacement).arg(expectedDisplacement)));
        }
    }

    // ... while Y and Z stay held at zero everywhere.
    for (uint i=0;i<model.getNNodes();i++)
    {
        QVERIFY(std::fabs(nodeValue(model,R_VARIABLE_DISPLACEMENT,1,i)) < 1.0e-14);
        QVERIFY(std::fabs(nodeValue(model,R_VARIABLE_DISPLACEMENT,2,i)) < 1.0e-14);
    }

    // Uniform axial stress F/A, checked away from the loaded end.
    double expectedStress = tipForce / barArea;
    uint nChecked = 0;
    for (uint i=0;i<model.getNElements();i++)
    {
        if (!R_ELEMENT_TYPE_IS_VOLUME(model.getElement(i).getType()))
        {
            continue;
        }
        RR3Vector center;
        model.getElement(i).findCenter(model.getNodes(),center[0],center[1],center[2]);
        if (center[0] < 0.2*barLength || center[0] > 0.8*barLength)
        {
            continue;
        }

        double stressX = elementValue(model,R_VARIABLE_STRESS_X,i);
        QVERIFY2(std::fabs(stressX-expectedStress) < 0.05*expectedStress,
                 qPrintable(QString("Element %1: stress X = %2 Pa, expected %3 Pa").arg(i).arg(stressX).arg(expectedStress)));

        // Uniaxial tension - von Mises equals the axial stress.
        double vonMises = elementValue(model,R_VARIABLE_STRESS_VON_MISES,i);
        QVERIFY2(std::fabs(vonMises-expectedStress) < 0.05*expectedStress,
                 qPrintable(QString("Element %1: von Mises = %2 Pa, expected %3 Pa").arg(i).arg(vonMises).arg(expectedStress)));

        nChecked++;
    }
    QVERIFY2(nChecked > 0,"No interior element was checked");

    // The reaction at the fixed end balances the applied force.
    double reaction = 0.0;
    for (uint j=0;j<2;j++)
    {
        for (uint k=0;k<2;k++)
        {
            reaction += nodeValue(model,R_VARIABLE_FORCE,0,nodeId(0,j,k));
        }
    }
    QVERIFY2(std::fabs(reaction+tipForce) < 0.02*tipForce,
             qPrintable(QString("Reaction = %1 N, expected %2 N").arg(reaction).arg(-tipForce)));
}

//! The reported von Mises stress has to be the classical invariant of the
//! stored stress components, which combines the normal and the shear part in
//! quadrature rather than by adding them.
void TestSolverStress::vonMisesMatchesComponents()
{
    RModel model = buildBar(1000.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    uint nShearElements = 0;

    for (uint i=0;i<model.getNElements();i++)
    {
        if (!R_ELEMENT_TYPE_IS_VOLUME(model.getElement(i).getType()))
        {
            continue;
        }

        double sx = elementValue(model,R_VARIABLE_STRESS_X,i);
        double sy = elementValue(model,R_VARIABLE_STRESS_Y,i);
        double sz = elementValue(model,R_VARIABLE_STRESS_Z,i);
        double tyz = elementValue(model,R_VARIABLE_STRESS_YZ,i);
        double txz = elementValue(model,R_VARIABLE_STRESS_XZ,i);
        double txy = elementValue(model,R_VARIABLE_STRESS_XY,i);

        double expected = std::sqrt(sx*sx + sy*sy + sz*sz - (sx*sy + sy*sz + sz*sx)
                                    + 3.0*(tyz*tyz + txz*txz + txy*txy));
        double vonMises = elementValue(model,R_VARIABLE_STRESS_VON_MISES,i);

        QVERIFY2(std::fabs(vonMises-expected) < 1.0e-6*std::max(1.0,std::fabs(expected)),
                 qPrintable(QString("Element %1: von Mises = %2 Pa, invariant of the components = %3 Pa")
                            .arg(i).arg(vonMises).arg(expected)));

        if (std::fabs(tyz) + std::fabs(txz) + std::fabs(txy) > 1.0e-6*std::fabs(sx))
        {
            nShearElements++;
        }
    }

    // The check only discriminates the two formulas where a shear component is
    // present, so make sure at least some elements carry one.
    QVERIFY2(nShearElements > 0,"No element carried a shear stress - the check would not discriminate");
}

//! The fundamental axial mode of a fixed-free bar is at c/(4*L) with
//! c = sqrt(E/rho). The modal setup has to report it in Hz.
void TestSolverStress::modalAxialBar()
{
    RModel model = buildBar(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS_MODAL));

    RModalSetup &modalSetup = model.getProblemSetup().getModalSetup();
    modalSetup.setMethod(R_MODAL_MULTIPLE_MODES);
    modalSetup.setNModesToExtract(4);
    modalSetup.setNIterations(300);
    modalSetup.setConvergenceValue(1.0e-12);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    // Modes are processed from the highest index down, so when the run is over
    // the modal setup holds the fundamental one. For a fixed-free bar that is
    // the first axial mode at c/(4*L) with c = sqrt(E/rho).
    double soundSpeed = std::sqrt(elasticityModulus/density);
    double expectedFrequency = soundSpeed / (4.0 * barLength);
    double frequency = modalSetup.getFrequency();

    QVERIFY2(std::isfinite(frequency) && frequency > 0.0,
             qPrintable(QString("Frequency = %1 Hz is not a usable value").arg(frequency)));
    QVERIFY2(std::fabs(frequency-expectedFrequency) < 0.02*expectedFrequency,
             qPrintable(QString("Fundamental frequency = %1 Hz, expected %2 Hz").arg(frequency).arg(expectedFrequency)));

    // Every extracted mode is stored as a displacement field.
    uint displacementPosition = model.findVariable(R_VARIABLE_DISPLACEMENT);
    QVERIFY(displacementPosition != RConstants::eod);

    double maxDisplacement = 0.0;
    for (uint i=0;i<model.getNNodes();i++)
    {
        maxDisplacement = std::max(maxDisplacement,std::fabs(nodeValue(model,R_VARIABLE_DISPLACEMENT,0,i)));
    }
    QVERIFY2(maxDisplacement > 0.0,"The mode shape is identically zero");
}

//! The same bar built from truss elements has to give the same closed form
//! answer - the axial stiffness must carry the integration weight, and the
//! reported axial stress must be a stress and not an axial force.
void TestSolverStress::staticTrussBar()
{
    const double tipForce = 1000.0; // [N]

    RModel model = buildTruss(tipForce);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double expectedDisplacement = tipForce * barLength / (elasticityModulus * barArea);
    double tipDisplacement = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,nSlices);
    QVERIFY2(std::fabs(tipDisplacement-expectedDisplacement) < 0.01*expectedDisplacement,
             qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tipDisplacement).arg(expectedDisplacement)));

    // The displacement grows linearly along a uniformly loaded bar.
    for (uint i=0;i<=nSlices;i++)
    {
        double expected = expectedDisplacement * double(i) / double(nSlices);
        double value = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,i);
        QVERIFY2(std::fabs(value-expected) < 0.01*expectedDisplacement,
                 qPrintable(QString("Node %1: displacement = %2 m, expected %3 m").arg(i).arg(value).arg(expected)));
    }

    double expectedStress = tipForce / barArea;
    for (uint i=0;i<nSlices;i++)
    {
        double normalStress = elementValue(model,R_VARIABLE_STRESS_NORMAL,i);
        QVERIFY2(std::fabs(normalStress-expectedStress) < 0.01*expectedStress,
                 qPrintable(QString("Element %1: normal stress = %2 Pa, expected %3 Pa").arg(i).arg(normalStress).arg(expectedStress)));
    }

    double reaction = nodeValue(model,R_VARIABLE_FORCE,0,0);
    QVERIFY2(std::fabs(reaction+tipForce) < 0.01*tipForce,
             qPrintable(QString("Reaction = %1 N, expected %2 N").arg(reaction).arg(-tipForce)));
}

//! A truss bar has the same axial modes as the solid one.
void TestSolverStress::modalTrussBar()
{
    RModel model = buildTruss(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS_MODAL));

    RModalSetup &modalSetup = model.getProblemSetup().getModalSetup();
    modalSetup.setMethod(R_MODAL_MULTIPLE_MODES);
    modalSetup.setNModesToExtract(3);
    modalSetup.setNIterations(300);
    modalSetup.setConvergenceValue(1.0e-12);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double soundSpeed = std::sqrt(elasticityModulus/density);
    double expectedFrequency = soundSpeed / (4.0 * barLength);
    double frequency = modalSetup.getFrequency();

    QVERIFY2(std::fabs(frequency-expectedFrequency) < 0.02*expectedFrequency,
             qPrintable(QString("Fundamental frequency = %1 Hz, expected %2 Hz").arg(frequency).arg(expectedFrequency)));
}

//! A roller on the free end face restrains the direction of its local frame.
//!
//! The face normal points along the bar, so falling back to the geometry clamps
//! the axial direction and nothing moves. Entering a transverse direction has
//! to restrain that direction instead and leave the bar free to stretch.
//!
//! The global lateral restraint has to be left out here, because a globally
//! phrased constraint on a node which carries a local frame is read in that
//! frame and would lock the tip completely. Without it this slender one element
//! thick bar is soft in bending, so only the presence or absence of the axial
//! restraint is compared, never the magnitude.
void TestSolverStress::surfaceConstraintUsesEnteredDirection()
{
    const double tipForce = 1000.0; // [N]
    double freeDisplacement = tipForce * barLength / (elasticityModulus * barArea);

    RModel model = buildBarWithRoller(tipForce,true,false,RR3Vector(0.0,1.0,0.0),false);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double tipDisplacement = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,nodeId(nSlices,0,0));

    QVERIFY2(std::fabs(tipDisplacement) > 0.5*freeDisplacement,
             qPrintable(QString("Tip displacement = %1 m - the axial direction is still restrained, "
                                "so the entered local direction was ignored").arg(tipDisplacement)));
}

//! With the entered direction switched off, the local frame comes from the
//! element normals as before. The end face normal points along the bar, so the
//! same boundary condition now clamps the free end and nothing moves.
void TestSolverStress::surfaceConstraintFallsBackToTheNormal()
{
    const double tipForce = 1000.0; // [N]

    RModel model = buildBarWithRoller(tipForce,false,false,RR3Vector(0.0,1.0,0.0),false);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double freeDisplacement = tipForce * barLength / (elasticityModulus * barArea);
    double tipDisplacement = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,nodeId(nSlices,0,0));

    QVERIFY2(std::fabs(tipDisplacement) < 0.02*freeDisplacement,
             qPrintable(QString("Tip displacement = %1 m, expected the end to be clamped by its normal")
                        .arg(tipDisplacement)));
}

//! Entering the direction the geometry would have produced anyway has to leave
//! the answer untouched, which shows the entered direction feeds the local
//! rotation machinery in the same way and not just differently.
//!
//! The roller sits on the root face, which is fully fixed already, and names
//! the direction its own normal would have given. It therefore adds nothing,
//! and the bar still has to stretch by exactly F*L/(E*A).
void TestSolverStress::explicitDirectionMatchingTheNormalAgrees()
{
    const double tipForce = 1000.0; // [N]

    RModel model = buildBarWithRoller(tipForce,true,true,RR3Vector(1.0,0.0,0.0),true);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    double expectedDisplacement = tipForce * barLength / (elasticityModulus * barArea);
    double tipDisplacement = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,nodeId(nSlices,0,0));

    QVERIFY2(std::fabs(tipDisplacement-expectedDisplacement) < 0.02*expectedDisplacement,
             qPrintable(QString("Tip displacement = %1 m, expected %2 m").arg(tipDisplacement).arg(expectedDisplacement)));
}

//! A roller may only add a reaction along the direction it restrains.
//!
//! The nodal force is recovered from the global element stiffness, so at a free
//! degree of freedom it equals the load applied there - here the share of the
//! bar weight carried by that node, which does not depend on the constraints.
//! Adding the roller may therefore only change the nodal force along its own
//! local direction; the two components across it have to stay put. That fails
//! when the element load vector is rotated into the node local frame with the
//! wrong transform, because the solution then satisfies equilibrium with a
//! rotated load instead of the real one.
void TestSolverStress::reactionsBalanceGravityWithTiltedRoller()
{
    RModel withRoller = buildBarUnderGravityWithTiltedRoller();
    withRoller.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    RModel plain = buildBarUnderGravity();
    plain.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(withRoller,solverError),qPrintable(solverError));
    QVERIFY2(runSolver(plain,solverError),qPrintable(solverError));

    RR3Vector d(1.0,1.0,1.0);
    d.normalize();

    uint slice = nSlices/2;

    for (uint j=0;j<2;j++)
    {
        for (uint k=0;k<2;k++)
        {
            uint node = nodeId(slice,j,k);

            RR3Vector difference(0.0,0.0,0.0);
            double reference = 0.0;
            for (uint c=0;c<3;c++)
            {
                double a = nodeValue(withRoller,R_VARIABLE_FORCE,c,node);
                double b = nodeValue(plain,R_VARIABLE_FORCE,c,node);
                difference[c] = a - b;
                reference += b*b;
            }
            reference = std::sqrt(reference);

            double along = RR3Vector::dot(difference,d);
            double perpendicular = 0.0;
            for (uint c=0;c<3;c++)
            {
                double p = difference[c] - along*d[c];
                perpendicular += p*p;
            }
            perpendicular = std::sqrt(perpendicular);

            QVERIFY2(perpendicular < 0.01*reference,
                     qPrintable(QString("Node %1: the roller changed the nodal force by %2 N across the "
                                        "direction it restrains, against a nodal load of %3 N")
                                .arg(node).arg(perpendicular).arg(reference)));
        }
    }
}

//! Constraints coming from several entities have to combine on a shared node,
//! and a prescribed value has to survive the move into the node local frame.
//!
//! The whole volume carries a Displacement boundary condition holding Y and Z
//! at zero, and the free end face carries a roller along the bar axis with a
//! non-zero value. The tip node therefore collects three held directions from
//! two different entities, one of which prescribes a value. Reducing the node
//! to a single boundary condition would lose one of them; reading the global
//! Y and Z of the volume in the frame of the roller would hold the wrong
//! directions; and dropping the value would leave the bar unstretched.
void TestSolverStress::prescribedDisplacementIsAppliedInLocalFrame()
{
    const double prescribed = 1.0e-4; // [m]

    RModel model = buildBar(0.0,true);

    uint n00 = nodeId(nSlices,0,0);
    uint n01 = nodeId(nSlices,0,1);
    uint n10 = nodeId(nSlices,1,0);
    uint n11 = nodeId(nSlices,1,1);

    RElement t1(R_ELEMENT_TRI1);
    t1.setNodeId(0,n00);
    t1.setNodeId(1,n10);
    t1.setNodeId(2,n11);
    model.addElement(t1,true,0);

    RElement t2(R_ELEMENT_TRI1);
    t2.setNodeId(0,n00);
    t2.setNodeId(1,n11);
    t2.setNodeId(2,n01);
    model.addElement(t2,true,0);

    RSurface &surface = model.getSurface(0);
    surface.setName("Free end");
    surface.setThickness(0.0);

    RBoundaryCondition rollerBc(R_BOUNDARY_CONDITION_DISPLACEMENT_ROLLER);
    rollerBc.getComponent(rollerBc.findComponentPosition(R_VARIABLE_DISPLACEMENT)).add(0.0,prescribed);
    rollerBc.setExplicitLocalDirection(true);
    rollerBc.setLocalDirection(RR3Vector(1.0,0.0,0.0));
    surface.addBoundaryCondition(rollerBc);

    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    // The prescribed value arrives at the tip.
    for (uint j=0;j<2;j++)
    {
        for (uint k=0;k<2;k++)
        {
            uint node = nodeId(nSlices,j,k);
            double tipDisplacement = nodeValue(model,R_VARIABLE_DISPLACEMENT,0,node);
            QVERIFY2(std::fabs(tipDisplacement-prescribed) < 1.0e-3*prescribed,
                     qPrintable(QString("Node %1: displacement X = %2 m, expected the prescribed %3 m")
                                .arg(node).arg(tipDisplacement).arg(prescribed)));
        }
    }

    // The volume constraint is still read in global Y and Z.
    for (uint i=0;i<model.getNNodes();i++)
    {
        QVERIFY2(std::fabs(nodeValue(model,R_VARIABLE_DISPLACEMENT,1,i)) < 1.0e-14,
                 qPrintable(QString("Node %1 moved in Y").arg(i)));
        QVERIFY2(std::fabs(nodeValue(model,R_VARIABLE_DISPLACEMENT,2,i)) < 1.0e-14,
                 qPrintable(QString("Node %1 moved in Z").arg(i)));
    }

    // A uniform stretch of prescribed/L raises a uniform axial stress.
    double expectedStress = elasticityModulus * prescribed / barLength;
    uint nChecked = 0;
    for (uint i=0;i<model.getNElements();i++)
    {
        if (!R_ELEMENT_TYPE_IS_VOLUME(model.getElement(i).getType()))
        {
            continue;
        }
        RR3Vector center;
        model.getElement(i).findCenter(model.getNodes(),center[0],center[1],center[2]);
        if (center[0] < 0.2*barLength || center[0] > 0.8*barLength)
        {
            continue;
        }

        double stressX = elementValue(model,R_VARIABLE_STRESS_X,i);
        QVERIFY2(std::fabs(stressX-expectedStress) < 0.05*expectedStress,
                 qPrintable(QString("Element %1: stress X = %2 Pa, expected %3 Pa").arg(i).arg(stressX).arg(expectedStress)));
        nChecked++;
    }
    QVERIFY2(nChecked > 0,"No interior element was checked");
}

//! Two entities meeting at a node and prescribing different displacements in
//! the same direction cannot both be satisfied. That has to be reported rather
//! than silently resolved in favour of whichever was read last.
void TestSolverStress::contradictingConstraintsAreReported()
{
    RModel model = buildBar(0.0,false);

    // A second point entity on the nodes the first one already holds at zero,
    // this time asking them to move.
    for (uint j=0;j<2;j++)
    {
        for (uint k=0;k<2;k++)
        {
            RElement element(R_ELEMENT_POINT);
            element.setNodeId(0,nodeId(0,j,k));
            model.addElement(element,true,2);
        }
    }

    RPoint &movedPoint = model.getPoint(2);
    movedPoint.setName("Contradicting end");
    movedPoint.setVolume(0.0);

    RBoundaryCondition movedBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    movedBc.getComponent(movedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).add(0.0,1.0e-4);
    movedBc.getComponent(movedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).setEnabled(false);
    movedBc.getComponent(movedBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).setEnabled(false);
    movedPoint.addBoundaryCondition(movedBc);

    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(!runSolver(model,solverError),"The contradicting constraints were accepted");
    QVERIFY2(solverError.contains("contradict"),
             qPrintable(QString("Unexpected error message: %1").arg(solverError)));
}

//! The fixed end of a bar pulled at its tip takes the whole axial load. The
//! root nodes are held by the fixed end and, across the bar, by the lateral
//! restraint of the volume; the volume does not hold X, so none of the axial
//! reaction may be credited to it. The tip nodes are both loaded and held
//! laterally, which must not leak the load into the reactions.
void TestSolverStress::supportReactionsBalanceTipForce()
{
    const double tipForce = 1000.0; // [N]

    RModel model = buildBar(tipForce);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    RR3Vector fixed, bar;
    QVERIFY2(findSupportReaction(model,R_ENTITY_GROUP_POINT,"Fixed end",fixed),"Reaction of point 'Fixed end' is not stored");
    QVERIFY2(findSupportReaction(model,R_ENTITY_GROUP_VOLUME,"Bar",bar),"Reaction of volume 'Bar' is not stored");
    RR3Vector total = totalSupportReaction(model);
    RR3Vector load = model.getAppliedLoad();

    const double tolerance = 1.0e-3*tipForce;

    QVERIFY2(std::fabs(fixed[0]+tipForce) < tolerance,qPrintable("Fixed end reaction " + forceToString(fixed)));
    QVERIFY2(std::fabs(bar[0]) < tolerance,qPrintable("Lateral restraint reaction " + forceToString(bar)));
    // Own weight acts across the bar as well, so only the axial load is known.
    QVERIFY2(std::fabs(load[0]-tipForce) < tolerance,qPrintable("Applied load " + forceToString(load)));
    for (uint c=0;c<3;c++)
    {
        QVERIFY2(std::fabs(total[c]+load[c]) < tolerance,qPrintable("Total reaction " + forceToString(total) + " against load " + forceToString(load)));
        QVERIFY2(std::fabs(fixed[c]+bar[c]-total[c]) < tolerance,qPrintable("Supports do not add up to the total " + forceToString(total)));
    }
}

//! A bar clamped at both ends and heated is pushed back by both supports with
//! E*alpha*dT*A, in opposite directions. The thermal load is internal, so it
//! adds nothing to the axial applied load or to the axial total reaction.
void TestSolverStress::supportReactionsOfClampedHeatedBar()
{
    RModel model = buildBar(0.0);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    heatEntity(model.getVolume(0),0.0);

    RBoundaryCondition axialBc(R_BOUNDARY_CONDITION_DISPLACEMENT);
    axialBc.getComponent(axialBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_X)).add(0.0,0.0);
    axialBc.getComponent(axialBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Y)).add(0.0,0.0);
    axialBc.getComponent(axialBc.findComponentPosition(R_VARIABLE_DISPLACEMENT_Z)).add(0.0,0.0);
    model.getPoint(1).addBoundaryCondition(axialBc);

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    RR3Vector fixed, free;
    QVERIFY2(findSupportReaction(model,R_ENTITY_GROUP_POINT,"Fixed end",fixed),"Reaction of point 'Fixed end' is not stored");
    QVERIFY2(findSupportReaction(model,R_ENTITY_GROUP_POINT,"Free end",free),"Reaction of point 'Free end' is not stored");
    RR3Vector total = totalSupportReaction(model);
    RR3Vector load = model.getAppliedLoad();

    const double expected = elasticityModulus * heatedExpansion * heatedTemperatureRise * barArea;
    const double tolerance = 1.0e-3*expected;

    QVERIFY2(std::fabs(fixed[0]-expected) < tolerance,qPrintable("Fixed end reaction " + forceToString(fixed)));
    QVERIFY2(std::fabs(free[0]+expected) < tolerance,qPrintable("Free end reaction " + forceToString(free)));
    QVERIFY2(std::fabs(total[0]) < tolerance,qPrintable("Total reaction " + forceToString(total)));
    QVERIFY2(std::fabs(load[0]) < tolerance,qPrintable("Applied load " + forceToString(load)));
}

//! A cantilever under its own weight with a tilted roller at mid span. The
//! roller holds its nodes in a rotated node frame and can only push along its
//! direction, and together with the fixed end it carries the whole weight.
void TestSolverStress::supportReactionsBalanceGravityWithTiltedRoller()
{
    RModel model = buildBarUnderGravityWithTiltedRoller();
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    QString solverError;
    QVERIFY2(runSolver(model,solverError),qPrintable(solverError));

    RR3Vector fixed, roller;
    QVERIFY2(findSupportReaction(model,R_ENTITY_GROUP_POINT,"Fixed end",fixed),"Reaction of point 'Fixed end' is not stored");
    QVERIFY2(findSupportReaction(model,R_ENTITY_GROUP_SURFACE,"Mid span",roller),"Reaction of surface 'Mid span' is not stored");
    RR3Vector total = totalSupportReaction(model);
    RR3Vector load = model.getAppliedLoad();

    const double weight = density * barArea * barLength * gravityAcceleration;
    const double tolerance = 1.0e-3*std::fabs(weight);

    QVERIFY2(std::fabs(load[2]-weight) < tolerance,qPrintable("Applied load " + forceToString(load)));
    for (uint c=0;c<3;c++)
    {
        QVERIFY2(std::fabs(total[c]+load[c]) < tolerance,qPrintable("Total reaction " + forceToString(total) + " against load " + forceToString(load)));
        QVERIFY2(std::fabs(fixed[c]+roller[c]-total[c]) < tolerance,qPrintable("Supports do not add up to the total " + forceToString(total)));
    }

    // The roller pushes along (1,1,1) only, and it does carry part of the load.
    QVERIFY2(roller.length() > tolerance,qPrintable("Roller reaction " + forceToString(roller)));
    QVERIFY2(std::fabs(roller[0]-roller[1]) < tolerance && std::fabs(roller[0]-roller[2]) < tolerance,
             qPrintable("Roller reaction " + forceToString(roller) + " is not along its direction"));
}

QTEST_APPLESS_MAIN(TestSolverStress)

#include "tst_solver_stress.moc"
