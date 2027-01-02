#include <QTest>

#include "turbulent_flow_models.h"

using namespace TurbulentFlowModels;

namespace
{

//! Add volume of one element of given type which touches no other element.
RVolume &addVolume(RModel &model, RElementType type)
{
    const uint firstNode = model.getNNodes();
    const uint groupID = model.getNVolumes();
    const double x[8] = { 0.0,1.0,1.0,0.0,0.0,1.0,1.0,0.0 };
    const double y[8] = { 0.0,0.0,1.0,1.0,0.0,0.0,1.0,1.0 };
    for (uint i=0;i<8;i++)
    {
        model.addNode(RNode(x[i],y[i] - 10.0,double(i/4)));
    }
    const uint wedge[6] = { 0,1,2,4,5,6 };
    RElement element(type);
    for (uint i=0;i<element.size();i++)
    {
        element.setNodeId(i,firstNode + ((type == R_ELEMENT_WEDGE1) ? wedge[i] : i));
    }
    model.addElement(element,true,groupID);
    return model.getVolume(groupID);
}

RMaterial buildMaterial(RMaterial::State state, RProblemType problemType)
{
    RMaterial material(state);
    for (RMaterialProperty::Type type : RMaterialProperty::getTypes(problemType))
    {
        RMaterialProperty property(type);
        property.add(293.15,1.0);
        material.add(property);
    }
    return material;
}

}

class TestSolverElementTypes : public QObject
{
    Q_OBJECT

private slots:

    void unsupportedVolumeStopsSolver_data();
    void unsupportedVolumeStopsSolver();
    void unsupportedVolumeOfOtherProblemIsIgnored();
};

void TestSolverElementTypes::unsupportedVolumeStopsSolver_data()
{
    QTest::addColumn<int>("problemType");
    QTest::addColumn<int>("elementType");

    for (RProblemType problemType : { R_PROBLEM_ACOUSTICS,R_PROBLEM_ELECTROSTATICS,R_PROBLEM_MAGNETOSTATICS,
                                      R_PROBLEM_FLUID,R_PROBLEM_FLUID_HEAT,R_PROBLEM_FLUID_PARTICLE,R_PROBLEM_HEAT,
                                      R_PROBLEM_STRESS,R_PROBLEM_STRESS_MODAL,R_PROBLEM_POTENTIAL })
    {
        for (RElementType elementType : { R_ELEMENT_WEDGE1,R_ELEMENT_HEXA1 })
        {
            QTest::newRow(qPrintable(RProblem::getId(problemType) + " " + RElement::getName(elementType)))
                << int(problemType) << int(elementType);
        }
    }
}

//! Elements without shape functions used to be left out and the solver finished with zero results.
void TestSolverElementTypes::unsupportedVolumeStopsSolver()
{
    QFETCH(int,problemType);
    QFETCH(int,elementType);

    const RProblemType problem = RProblemType(problemType);
    const bool fluid = (problem & (R_PROBLEM_FLUID | R_PROBLEM_FLUID_HEAT | R_PROBLEM_FLUID_PARTICLE));

    RModel model;
    addVolume(model,RElementType(elementType)).setMaterial(buildMaterial(fluid ? RMaterial::Liquid : RMaterial::Solid,problem));
    model.setProblemTaskTree(RProblemTaskItem(problem));

    QString errorMessage;
    QVERIFY(!runSolver(model,errorMessage));
    QVERIFY2(errorMessage.contains("Unsupported element type") &&
             errorMessage.contains(RElement::getName(RElementType(elementType))),qPrintable(errorMessage));
}

//! Only elements the solver computes matter.
void TestSolverElementTypes::unsupportedVolumeOfOtherProblemIsIgnored()
{
    const Channel c{10,4,2.5,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,20,density*c.speed*height/30.0);
    addVolume(model,R_ELEMENT_HEXA1);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));
    QVERIFY(value(model,R_VARIABLE_VELOCITY,c.node(5,4,0)) > c.speed);
}

QTEST_APPLESS_MAIN(TestSolverElementTypes)

#include "tst_solver_element_types.moc"
