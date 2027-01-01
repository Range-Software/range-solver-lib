#include <QTest>

#include <cmath>

#include "turbulent_flow_models.h"

namespace
{

constexpr double hotTemperature = 400.0;     // [K]
constexpr double fluidTemperature = 293.15;  // [K]
constexpr double fluidDensity = 1.2041;      // [kg/m^3]
constexpr double fluidViscosity = 1.8205e-5; // [kg/(m*s)]
constexpr double fluidCapacity = 1005.0;     // [J/(kg*K)]
constexpr double fluidConductivity = 0.0257; // [W/(m*K)]
constexpr double fluidExpansion = 0.00341;   // [1/K]
constexpr double fluidVelocity = 5.0;        // [m/s]
constexpr double density = 1000.0;           // [kg/m^3]
constexpr double capacity = 100.0;           // [J/(kg*K)]
constexpr uint nLayers = 5;

enum class Tasks
{
    Single,
    Group,
    Transient
};

RMaterialProperty materialProperty(RMaterialProperty::Type type, double value)
{
    RMaterialProperty result(type);
    result.clear();
    result.add(293.15,value);
    return result;
}

void setComponent(RBoundaryCondition &condition, RVariableType type, double value)
{
    RConditionComponent &component = condition.getComponent(condition.findComponentPosition(type));
    component.clear();
    component.add(0.0,value);
}

//! Natural convection on a horizontal plate.
double naturalCoefficient(double temperature, double diameter)
{
    const double Ra = std::pow(fluidDensity,2) * 9.81 * fluidExpansion * std::fabs(temperature - fluidTemperature)
                    * std::pow(diameter,3) / std::pow(fluidViscosity,2)
                    * fluidCapacity * fluidViscosity / fluidConductivity;
    const double Nu = Ra < 2.0e7 ? 0.54*std::pow(Ra,0.25) : 0.14*std::cbrt(Ra);
    return Nu * fluidConductivity / diameter;
}

//! Column of a solid held at 400 K at the bottom and cooled by convection at the top.
class Column
{

    public:

        RModel model;

    private:

        double length;
        double conductivity;

    public:

        Column(double length, double conductivity, double thickness, double initialTemperature)
            : length(length)
            , conductivity(conductivity)
        {
            this->model.setNNodes(4*(nLayers + 1));
            for (uint i=0;i<=nLayers;i++)
            {
                for (uint j=0;j<4;j++)
                {
                    this->model.getNode(4*i + j).set((j == 1 || j == 2) ? 0.5*length : 0.0,
                                                     j > 1 ? 0.5*length : 0.0,
                                                     length*double(i)/double(nLayers));
                }
            }
            const uint top = 4*nLayers;
            TurbulentFlowModels::addQuad(this->model,0,0,3,2,1);
            TurbulentFlowModels::addQuad(this->model,1,top,top + 1,top + 2,top + 3);
            for (uint i=0;i<top;i+=4)
            {
                TurbulentFlowModels::addHexahedron(this->model,{i,i+1,i+2,i+3,i+4,i+5,i+6,i+7});
            }

            RMaterial material(RMaterial::Solid);
            material.setName("Solid");
            material.add(materialProperty(RMaterialProperty::Density,density));
            material.add(materialProperty(RMaterialProperty::HeatCapacity,capacity));
            material.add(materialProperty(RMaterialProperty::ThermalConductivity,conductivity));
            material.add(materialProperty(RMaterialProperty::Emissivity,0.0));
            this->model.getVolume(0).setName("Column");
            this->model.getVolume(0).setMaterial(material);
            this->model.getSurface(0).setName("Bottom");
            this->model.getSurface(1).setName("Top");
            this->model.getSurface(1).setThickness(thickness);
            if (thickness > 0.0)
            {
                this->model.getSurface(1).setMaterial(material);
            }

            RInitialCondition initial(R_INITIAL_CONDITION_TEMPERATURE);
            initial.getComponent(initial.findComponentPosition(R_VARIABLE_TEMPERATURE)).add(0.0,initialTemperature);
            this->model.getVolume(0).addInitialCondition(initial);
            this->model.getSurface(1).addInitialCondition(initial);

            RBoundaryCondition hot(R_BOUNDARY_CONDITION_TEMPERATURE);
            setComponent(hot,R_VARIABLE_TEMPERATURE,hotTemperature);
            this->model.getSurface(0).addBoundaryCondition(hot);

            RMatrixSolverConf &conf = this->model.getMatrixSolverConf(RMatrixSolverConf::CG);
            conf.setSolverCvgValue(1.0e-12);
            conf.setOutputFrequency(0);
            this->model.getTimeSolver().setEnabled(false);
        }

        void setConvection(RBoundaryConditionType type, double diameter)
        {
            RBoundaryCondition condition(type);
            setComponent(condition,R_VARIABLE_FLUID_TEMPERATURE,fluidTemperature);
            if (type == R_BOUNDARY_CONDITION_CONVECTION_SIMPLE)
            {
                setComponent(condition,R_VARIABLE_CONVECTION_COEFFICIENT,15.0);
            }
            else
            {
                setComponent(condition,R_VARIABLE_DENSITY,fluidDensity);
                setComponent(condition,R_VARIABLE_DYNAMIC_VISCOSITY,fluidViscosity);
                setComponent(condition,R_VARIABLE_HEAT_CAPACITY,fluidCapacity);
                setComponent(condition,R_VARIABLE_THERMAL_CONDUCTIVITY,fluidConductivity);
                setComponent(condition,R_VARIABLE_HYDRAULIC_DIAMETER,diameter);
            }
            if (type == R_BOUNDARY_CONDITION_CONVECTION_FORCED)
            {
                setComponent(condition,R_VARIABLE_VELOCITY,fluidVelocity);
            }
            if (type == R_BOUNDARY_CONDITION_CONVECTION_NATURAL)
            {
                setComponent(condition,R_VARIABLE_THERMAL_EXPANSION_COEFFICIENT,fluidExpansion);
            }
            this->model.getSurface(1).addBoundaryCondition(condition);
        }

        void setTasks(Tasks tasks, uint nIterations = 30)
        {
            const RProblemTaskItem heat(R_PROBLEM_HEAT);
            if (tasks == Tasks::Group)
            {
                RProblemTaskItem group;
                group.setNIterations(nIterations);
                group.setCvgValue(1.0e-8);
                group.addChild(heat);
                this->model.setProblemTaskTree(group);
                return;
            }
            this->model.setProblemTaskTree(heat);
            if (tasks == Tasks::Transient)
            {
                // Long enough to reach the steady state also by convection alone.
                const double time = density*capacity*this->length*(this->length/this->conductivity + 0.25);
                TurbulentFlowModels::setUpTimeSolver(this->model,100,time/5.0);
            }
        }

        double temperature() const
        {
            return TurbulentFlowModels::value(this->model,R_VARIABLE_TEMPERATURE,4*nLayers);
        }

        double coefficient() const
        {
            return TurbulentFlowModels::value(this->model,R_VARIABLE_HEAT_TRANSFER_COEFFICIENT,this->model.getSurface(1).get(0));
        }

        //! Heat flux stored on the top, positive into the fluid.
        double storedHeatFlux() const
        {
            return -TurbulentFlowModels::value(this->model,R_VARIABLE_HEAT_FLUX,this->model.getSurface(1).get(0),2);
        }

        //! Heat flux conducted through the column.
        double conductedHeatFlux() const
        {
            return this->conductivity * (hotTemperature - this->temperature()) / this->length;
        }

        //! Temperature of the top at which convection takes the heat conducted to it.
        double exactTemperature(double diameter) const
        {
            double lower = fluidTemperature;
            double upper = hotTemperature;
            for (uint i=0;i<100;i++)
            {
                const double middle = 0.5*(lower + upper);
                const bool tooHot = naturalCoefficient(middle,diameter)*(middle - fluidTemperature)
                                  > this->conductivity*(hotTemperature - middle)/this->length;
                (tooHot ? upper : lower) = middle;
            }
            return lower;
        }

};

uint nTaskIterations = 0;

void countTaskIterations(const RMessage &message)
{
    if (message.contains("Problem task iteration"))
    {
        nTaskIterations++;
    }
}

QStringList convectionWarnings;

void collectConvectionWarnings(const RMessage &message)
{
    if (message.getType() == RMessage::Warning && message.contains("Natural convection"))
    {
        convectionWarnings.append(message);
    }
}

void compare(double actual, double expected, double tolerance, const char *name)
{
    QVERIFY2(std::fabs(actual - expected) <= tolerance*std::fabs(expected),
             qPrintable(QString("%1 is %2 instead of %3").arg(name).arg(actual,0,'g',8).arg(expected,0,'g',8)));
}

}

class TestSolverConvection : public QObject
{

    Q_OBJECT

private slots:

    void naturalConvection_data();
    void naturalConvection();
    void iterationsEndWhenConverged();
    void singleSolveIsReported_data();
    void singleSolveIsReported();
    void heatFluxOnFaces_data();
    void heatFluxOnFaces();

};

void TestSolverConvection::naturalConvection_data()
{
    QTest::addColumn<int>("tasks");
    QTest::addColumn<double>("length");
    QTest::addColumn<double>("conductivity");
    QTest::addColumn<double>("thickness");
    QTest::addColumn<double>("initialTemperature");

    for (const Tasks tasks : {Tasks::Group,Tasks::Transient})
    {
        const char *name = tasks == Tasks::Group ? "steady" : "transient";
        for (const double length : {0.01,0.1,1.0,10.0})
        {
            QTest::addRow("%s, length %g m",name,length) << int(tasks) << length << 10.0*length << 0.0 << fluidTemperature;
        }
        QTest::addRow("%s, good conductor",name) << int(tasks) << 0.1 << 50.0 << 0.0 << fluidTemperature;
        QTest::addRow("%s, warm start",name) << int(tasks) << 0.1 << 1.0 << 0.0 << 350.0;
        QTest::addRow("%s, surface with thickness",name) << int(tasks) << 0.1 << 1.0 << 1.0e-4 << fluidTemperature;
    }
}

//! Heat conducted through the column is taken by natural convection, whatever the size of the model is.
void TestSolverConvection::naturalConvection()
{
    QFETCH(int,tasks);
    QFETCH(double,length);
    QFETCH(double,conductivity);
    QFETCH(double,thickness);
    QFETCH(double,initialTemperature);

    Column column(length,conductivity,thickness,initialTemperature);
    column.setConvection(R_BOUNDARY_CONDITION_CONVECTION_NATURAL,length);
    column.setTasks(Tasks(tasks));
    QString errorMessage;
    QVERIFY2(TurbulentFlowModels::runSolver(column.model,errorMessage),qPrintable(errorMessage));

    const double temperature = column.exactTemperature(length);
    const double coefficient = naturalCoefficient(temperature,length);
    const double heatFlux = coefficient * (temperature - fluidTemperature);
    compare(column.temperature(),temperature,1.0e-4,"temperature");
    compare(column.coefficient(),coefficient,1.0e-3,"heat transfer coefficient");
    compare(column.conductedHeatFlux(),heatFlux,2.0e-3,"conducted heat flux");
    compare(column.storedHeatFlux(),heatFlux,2.0e-3,"stored heat flux");
}

//! A group repeats the solve only when convection depends on the temperature, and ends when it no longer changes.
void TestSolverConvection::iterationsEndWhenConverged()
{
    const auto countIterations = [](RBoundaryConditionType type)
    {
        Column column(0.1,1.0,0.0,fluidTemperature);
        column.setConvection(type,0.1);
        column.setTasks(Tasks::Group,50);
        const RLogHandler logHandler = RLogger::getInstance().getLogHandler();
        nTaskIterations = 0;
        RLogger::getInstance().setLogHandler(countTaskIterations);
        QString errorMessage;
        TurbulentFlowModels::runSolver(column.model,errorMessage);
        RLogger::getInstance().flush();
        RLogger::getInstance().setLogHandler(logHandler);
        return nTaskIterations;
    };
    QCOMPARE(countIterations(R_BOUNDARY_CONDITION_CONVECTION_SIMPLE),1u);
    const uint n = countIterations(R_BOUNDARY_CONDITION_CONVECTION_NATURAL);
    QVERIFY2(n > 3 && n < 30,qPrintable(QString::number(n)));
}

void TestSolverConvection::singleSolveIsReported_data()
{
    QTest::addColumn<int>("type");
    QTest::addColumn<int>("tasks");
    QTest::addColumn<int>("nIterations");
    QTest::addColumn<bool>("exactStart");
    QTest::addColumn<bool>("reported");

    const int natural = int(R_BOUNDARY_CONDITION_CONVECTION_NATURAL);
    QTest::newRow("single") << natural << int(Tasks::Single) << 1 << false << true;
    QTest::newRow("group with one iteration") << natural << int(Tasks::Group) << 1 << false << true;
    QTest::newRow("group") << natural << int(Tasks::Group) << 30 << false << false;
    QTest::newRow("transient") << natural << int(Tasks::Transient) << 1 << false << false;
    QTest::newRow("single from the right temperature") << natural << int(Tasks::Single) << 1 << true << false;
    QTest::newRow("simple convection") << int(R_BOUNDARY_CONDITION_CONVECTION_SIMPLE) << int(Tasks::Single) << 1 << false << false;
    QTest::newRow("forced convection") << int(R_BOUNDARY_CONDITION_CONVECTION_FORCED) << int(Tasks::Single) << 1 << false << false;
}

//! A steady-state analysis warns once when natural convection was solved only for the initial temperature.
void TestSolverConvection::singleSolveIsReported()
{
    QFETCH(int,type);
    QFETCH(int,tasks);
    QFETCH(int,nIterations);
    QFETCH(bool,exactStart);
    QFETCH(bool,reported);

    const double exactTemperature = Column(0.1,1.0,0.0,fluidTemperature).exactTemperature(0.1);
    Column column(0.1,1.0,0.0,exactStart ? exactTemperature : 350.0);
    column.setConvection(RBoundaryConditionType(type),0.1);
    column.setTasks(Tasks(tasks),uint(nIterations));

    const RLogHandler logHandler = RLogger::getInstance().getLogHandler();
    convectionWarnings.clear();
    RLogger::getInstance().setLogHandler(collectConvectionWarnings);
    QString errorMessage;
    const bool success = TurbulentFlowModels::runSolver(column.model,errorMessage);
    RLogger::getInstance().flush();
    RLogger::getInstance().setLogHandler(logHandler);
    QVERIFY2(success,qPrintable(errorMessage));

    QCOMPARE(convectionWarnings.size(),reported ? 1 : 0);
    if (reported)
    {
        // Coefficients of the start and of the computed temperature.
        const QString used = QString::asprintf("%g W",naturalCoefficient(350.0,0.1));
        const QString computed = QString::asprintf("%g W",naturalCoefficient(column.temperature(),0.1));
        QVERIFY2(convectionWarnings.first().contains("'Top'"),qPrintable(convectionWarnings.first()));
        QVERIFY2(convectionWarnings.first().contains(used),qPrintable(convectionWarnings.first()));
        QVERIFY2(convectionWarnings.first().contains(computed),qPrintable(convectionWarnings.first()));
    }
}

void TestSolverConvection::heatFluxOnFaces_data()
{
    QTest::addColumn<int>("type");
    QTest::addColumn<double>("thickness");
    QTest::addColumn<int>("tasks");

    for (const double thickness : {0.0,1.0e-4})
    {
        for (const Tasks tasks : {Tasks::Single,Tasks::Transient})
        {
            const char *run = tasks == Tasks::Single ? "steady" : "transient";
            QTest::addRow("simple, %s, thickness %g",run,thickness) << int(R_BOUNDARY_CONDITION_CONVECTION_SIMPLE) << thickness << int(tasks);
            QTest::addRow("forced, %s, thickness %g",run,thickness) << int(R_BOUNDARY_CONDITION_CONVECTION_FORCED) << thickness << int(tasks);
            QTest::addRow("natural, %s, thickness %g",run,thickness) << int(R_BOUNDARY_CONDITION_CONVECTION_NATURAL) << thickness << int(tasks);
        }
    }
}

//! Results on a cooled face agree with the heat conducted to it, also when natural convection was solved only once.
void TestSolverConvection::heatFluxOnFaces()
{
    QFETCH(int,type);
    QFETCH(double,thickness);
    QFETCH(int,tasks);

    Column column(0.1,1.0,thickness,350.0);
    column.setConvection(RBoundaryConditionType(type),0.1);
    column.setTasks(Tasks(tasks));
    QString errorMessage;
    QVERIFY2(TurbulentFlowModels::runSolver(column.model,errorMessage),qPrintable(errorMessage));

    QVERIFY(column.conductedHeatFlux() > 1.0);
    compare(column.storedHeatFlux(),column.conductedHeatFlux(),2.0e-3,"stored heat flux");
    compare(column.coefficient()*(column.temperature() - fluidTemperature),column.conductedHeatFlux(),2.0e-3,"heat by the coefficient");
}

QTEST_APPLESS_MAIN(TestSolverConvection)
#include "tst_solver_convection.moc"
