#include <QFile>
#include <QTemporaryDir>
#include <QTest>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

#include <rml_view_factor_matrix.h>

#include "turbulent_flow_models.h"

namespace
{

typedef std::array<double,3> Point;

constexpr double sigma = 5.670367e-8;            // [W/(m^2*K^4)]
constexpr double ambientTemperature = 300.0;     // [K]
constexpr double hotTemperature = 600.0;         // [K]
constexpr double shellThickness = 0.01;          // [m]
constexpr double shellDensity = 1000.0;          // [kg/m^3]
constexpr double shellCapacity = 500.0;          // [J/(kg*K)]

double emission(double temperature)
{
    return sigma * std::pow(temperature,4);
}

RMaterialProperty materialProperty(RMaterialProperty::Type type, double value)
{
    RMaterialProperty result(type);
    result.clear();
    result.add(293.15,value);
    return result;
}

//! Surfaces exchanging radiation with each other and with surroundings at 300 K.
class RadiationModel
{

    public:

        RModel model;

    private:

        QTemporaryDir directory;
        std::vector<Point> points;
        std::vector<std::array<uint,4>> triangles;
        uint resolution;
        bool binary;

    public:

        explicit RadiationModel(uint resolution = R_RADIATION_RESOLUTION_LOW, bool binary = true)
            : resolution(resolution)
            , binary(binary)
        {
        }

        QString viewFactorFile() const
        {
            return this->directory.filePath("model." + RViewFactorMatrix::getDefaultFileExtension(this->binary));
        }

        uint addPoint(const Point &point)
        {
            this->points.push_back(point);
            return uint(this->points.size() - 1);
        }

        //! Rectangle of n x n pairs of triangles, its normal is u x v.
        void addRectangle(uint surfaceID, const Point &origin, const Point &u, const Point &v, uint n)
        {
            const uint first = uint(this->points.size());
            for (uint j=0;j<=n;j++)
            {
                for (uint i=0;i<=n;i++)
                {
                    Point point;
                    for (uint k=0;k<3;k++)
                    {
                        point[k] = origin[k] + u[k]*double(i)/double(n) + v[k]*double(j)/double(n);
                    }
                    this->addPoint(point);
                }
            }
            for (uint j=0;j<n;j++)
            {
                for (uint i=0;i<n;i++)
                {
                    const uint a = first + i + (n+1)*j;
                    this->triangles.push_back({surfaceID,a,a+1,a+n+2});
                    this->triangles.push_back({surfaceID,a,a+n+2,a+n+1});
                }
            }
        }

        //! Unit box with normals pointing inside. Surface 0 is its bottom, surface 1 are the other sides.
        void addBox(uint n)
        {
            this->addRectangle(0,{0,0,0},{1,0,0},{0,1,0},n);
            this->addRectangle(1,{0,0,1},{0,1,0},{1,0,0},n);
            this->addRectangle(1,{0,0,0},{0,1,0},{0,0,1},n);
            this->addRectangle(1,{1,0,0},{0,0,1},{0,1,0},n);
            this->addRectangle(1,{0,0,0},{0,0,1},{1,0,0},n);
            this->addRectangle(1,{0,1,0},{1,0,0},{0,0,1},n);
        }

        //! Sphere made of an octahedron divided given number of times.
        void addSphere(uint surfaceID, double radius, uint nDivisions, bool normalOutside)
        {
            std::vector<Point> nodes = { {1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1} };
            std::vector<std::array<uint,3>> faces = { {0,2,4},{2,1,4},{1,3,4},{3,0,4},{2,0,5},{1,2,5},{3,1,5},{0,3,5} };
            for (uint i=0;i<nDivisions;i++)
            {
                std::map<std::pair<uint,uint>,uint> middles;
                auto middle = [&](uint a, uint b)
                {
                    const std::pair<uint,uint> edge(std::min(a,b),std::max(a,b));
                    auto iter = middles.find(edge);
                    if (iter != middles.end())
                    {
                        return iter->second;
                    }
                    Point point;
                    double length = 0.0;
                    for (uint k=0;k<3;k++)
                    {
                        point[k] = nodes[a][k] + nodes[b][k];
                        length += point[k]*point[k];
                    }
                    for (double &rValue : point)
                    {
                        rValue /= std::sqrt(length);
                    }
                    nodes.push_back(point);
                    return middles[edge] = uint(nodes.size() - 1);
                };
                std::vector<std::array<uint,3>> divided;
                for (const auto &face : faces)
                {
                    const uint a = middle(face[0],face[1]);
                    const uint b = middle(face[1],face[2]);
                    const uint c = middle(face[2],face[0]);
                    divided.push_back({face[0],a,c});
                    divided.push_back({face[1],b,a});
                    divided.push_back({face[2],c,b});
                    divided.push_back({a,b,c});
                }
                faces = divided;
            }
            const uint first = uint(this->points.size());
            for (const Point &node : nodes)
            {
                this->addPoint({node[0]*radius,node[1]*radius,node[2]*radius});
            }
            for (const auto &face : faces)
            {
                this->triangles.push_back({surfaceID,first+face[0],first+face[normalOutside ? 1 : 2],first+face[normalOutside ? 2 : 1]});
            }
        }

        //! Column of cubes along Z, surface 0 is its bottom and surface 1 its top. Both are only faces of the volume.
        void addColumn(uint n, double length)
        {
            for (uint k=0;k<=n;k++)
            {
                for (uint i=0;i<4;i++)
                {
                    this->addPoint({(i == 1 || i == 2) ? 0.1 : 0.0,(i > 1) ? 0.1 : 0.0,length*double(k)/double(n)});
                }
            }
            this->triangles.push_back({0,0,2,1});
            this->triangles.push_back({0,0,3,2});
            this->triangles.push_back({1,4*n,4*n+1,4*n+2});
            this->triangles.push_back({1,4*n,4*n+2,4*n+3});
        }

        void build()
        {
            this->model.setNNodes(uint(this->points.size()));
            for (uint i=0;i<this->points.size();i++)
            {
                this->model.getNode(i).set(this->points[i][0],this->points[i][1],this->points[i][2]);
            }
            std::map<std::pair<uint,uint>,std::vector<uint>> edges;
            for (uint i=0;i<this->triangles.size();i++)
            {
                RElement element(R_ELEMENT_TRI1);
                for (uint j=0;j<3;j++)
                {
                    const uint a = this->triangles[i][1+j];
                    const uint b = this->triangles[i][1+(j+1)%3];
                    element.setNodeId(j,a);
                    edges[std::make_pair(std::min(a,b),std::max(a,b))].push_back(i);
                }
                this->model.addElement(element,true,this->triangles[i][0]);
            }
            // Elements are joined to patches through their neighbors.
            std::vector<RUVector> neighbors(this->model.getNElements());
            for (const auto &edge : edges)
            {
                if (edge.second.size() == 2)
                {
                    neighbors[edge.second[0]].push_back(edge.second[1]);
                    neighbors[edge.second[1]].push_back(edge.second[0]);
                }
            }
            this->model.setSurfaceNeighbors(neighbors);

            this->model.getProblemSetup().getRadiationSetup().setResolution(RRadiationResolution(this->resolution));
            this->model.getProblemSetup().getRadiationSetup().setViewFactorMatrixFile(this->viewFactorFile());
            this->model.getTimeSolver().setEnabled(false);
            this->model.getMatrixSolverConf(RMatrixSolverConf::CG).setOutputFrequency(0);
            this->model.getMatrixSolverConf(RMatrixSolverConf::GMRES).setOutputFrequency(0);
            this->model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_RADIATIVE_HEAT));
        }

        //! Patch size is the largest distance of its elements.
        void setRadiation(uint surfaceID, double emissivity, uint patchSize = 1, double thickness = shellThickness)
        {
            RSurface &rSurface = this->model.getSurface(surfaceID);
            rSurface.setName(QString("Surface %1").arg(surfaceID));
            rSurface.setThickness(thickness);

            RMaterial material(RMaterial::Solid);
            material.setName("Wall");
            material.add(materialProperty(RMaterialProperty::Density,shellDensity));
            material.add(materialProperty(RMaterialProperty::HeatCapacity,shellCapacity));
            material.add(materialProperty(RMaterialProperty::ThermalConductivity,200.0));
            material.add(materialProperty(RMaterialProperty::Emissivity,emissivity));
            rSurface.setMaterial(material);

            RBoundaryCondition bc(R_BOUNDARY_CONDITION_RADIATION);
            const std::vector<std::pair<RVariableType,double>> values = { { R_VARIABLE_RADIATION_EMITTER, 1.0 },
                                                                          { R_VARIABLE_RADIATION_RECEIVER, 1.0 },
                                                                          { R_VARIABLE_PATCH_SIZE, double(patchSize) },
                                                                          { R_VARIABLE_PATCH_AREA, 1.0e6 },
                                                                          { R_VARIABLE_SEPARATION_ANGLE, 30.0 } };
            for (const auto &value : values)
            {
                RConditionComponent &rComponent = bc.getComponent(bc.findComponentPosition(value.first));
                rComponent.clear();
                rComponent.add(0.0,value.second);
            }
            rSurface.addBoundaryCondition(bc);

            for (uint i=rSurface.getNEnvironmentConditions();i>0;i--)
            {
                rSurface.removeEnvironmentCondition(i-1);
            }
            REnvironmentCondition ec(R_ENVIRONMENT_CONDITION_TEMPERATURE);
            RConditionComponent &rComponent = ec.getComponent(ec.findComponentPosition(R_VARIABLE_TEMPERATURE));
            rComponent.clear();
            rComponent.add(0.0,ambientTemperature);
            rSurface.addEnvironmentCondition(ec);
        }

        void setTemperature(uint surfaceID, double temperature)
        {
            RBoundaryCondition bc(R_BOUNDARY_CONDITION_TEMPERATURE);
            bc.getComponent(bc.findComponentPosition(R_VARIABLE_TEMPERATURE)).add(0.0,temperature);
            this->model.getSurface(surfaceID).addBoundaryCondition(bc);
        }

        void setHeat(uint surfaceID, double heat, double initialTemperature)
        {
            RBoundaryCondition bc(R_BOUNDARY_CONDITION_HEAT);
            bc.getComponent(bc.findComponentPosition(R_VARIABLE_HEAT)).add(0.0,heat);
            this->model.getSurface(surfaceID).addBoundaryCondition(bc);
            RInitialCondition ic(R_INITIAL_CONDITION_TEMPERATURE);
            ic.getComponent(ic.findComponentPosition(R_VARIABLE_TEMPERATURE)).add(0.0,initialTemperature);
            this->model.getSurface(surfaceID).addInitialCondition(ic);
        }

        //! Solve a heat problem together with radiation until heat does not change.
        void setCoupled(RProblemType heatProblemType, uint nIterations)
        {
            RProblemTaskItem taskTree;
            taskTree.setNIterations(nIterations);
            taskTree.setCvgValue(1.0e-6);
            taskTree.addChild(RProblemTaskItem(heatProblemType));
            taskTree.addChild(RProblemTaskItem(R_PROBLEM_RADIATIVE_HEAT));
            this->model.setProblemTaskTree(taskTree);
        }

        void solve()
        {
            RSolver solver(this->model,QString(),QString());
            solver.run();
        }

        //! Mean heat absorbed by a surface without the emitted one [W/m^2].
        double heat(uint surfaceID) const
        {
            const RVariable &rHeat = this->model.getVariable(this->model.findVariable(R_VARIABLE_HEAT_RADIATION));
            const RSurface &rSurface = this->model.getSurface(surfaceID);
            double heat = 0.0;
            double area = 0.0;
            for (uint i=0;i<rSurface.size();i++)
            {
                double elementArea = 0.0;
                this->model.getElement(rSurface.get(i)).findArea(this->model.getNodes(),elementArea);
                heat += elementArea * rHeat.getValue(0,rSurface.get(i));
                area += elementArea;
            }
            return heat / area;
        }

        double area(uint surfaceID) const
        {
            return this->model.getSurface(surfaceID).findArea(this->model.getNodes(),this->model.getElements());
        }

        //! Temperature of the first node of a surface.
        double temperature(uint surfaceID) const
        {
            const RVariable &rTemperature = this->model.getVariable(this->model.findVariable(R_VARIABLE_TEMPERATURE));
            return rTemperature.getValue(0,this->model.getElement(this->model.getSurface(surfaceID).get(0)).getNodeId(0));
        }

};

void compare(double value, double expected, double tolerance, const char *name)
{
    QVERIFY2(std::fabs(value - expected) <= tolerance * std::fabs(expected),
             qPrintable(QString("%1: %2, expected %3").arg(name).arg(value).arg(expected)));
}

} // namespace

class TestSolverRadiation : public QObject
{
    Q_OBJECT

private slots:

    void closedBox_data();
    void closedBox();
    void uniformTemperature();
    void spheres();
    void parallelPlates();
    void hiddenPlate();
    void openPlate();
    void heatedWall_data();
    void heatedWall();
    void heatedWallBalance_data();
    void heatedWallBalance();
    void radiatingFace_data();
    void radiatingFace();
    void oldViewFactorsAreNotUsed();
};

void TestSolverRadiation::closedBox_data()
{
    QTest::addColumn<double>("emissivity1");
    QTest::addColumn<double>("emissivity2");
    QTest::addColumn<uint>("patchSize");
    QTest::addColumn<double>("tolerance");

    QTest::newRow("black") << 1.0 << 1.0 << 1u << 0.005;
    QTest::newRow("black, larger patches") << 1.0 << 1.0 << 3u << 0.02;
    QTest::newRow("grey") << 0.5 << 0.3 << 1u << 0.02;
    QTest::newRow("grey, larger patches") << 0.5 << 0.3 << 3u << 0.02;
}

//! Hot bottom of a box with cold walls. Corners are closed only if surfaces which reach behind the patch are seen.
void TestSolverRadiation::closedBox()
{
    QFETCH(double,emissivity1);
    QFETCH(double,emissivity2);
    QFETCH(uint,patchSize);
    QFETCH(double,tolerance);

    RadiationModel box;
    box.addBox(2);
    box.build();
    box.setRadiation(0,emissivity1,patchSize);
    box.setRadiation(1,emissivity2,patchSize);
    box.setTemperature(0,hotTemperature);
    box.setTemperature(1,ambientTemperature);
    box.solve();

    // Exact for uniform radiosity of the walls, which they nearly have.
    const double expected = (emission(hotTemperature) - emission(ambientTemperature))
                          / (1.0/emissivity1 + (1.0/emissivity2 - 1.0)/5.0);
    compare(box.heat(0),-expected,tolerance,"hot side");
    compare(box.heat(1),expected/5.0,tolerance,"cold sides");
}

//! Surfaces with the same temperature exchange no heat, whatever their emissivity is.
void TestSolverRadiation::uniformTemperature()
{
    RadiationModel box;
    box.addBox(2);
    box.build();
    box.setRadiation(0,0.0);
    box.setRadiation(1,0.4);
    box.setTemperature(0,ambientTemperature);
    box.setTemperature(1,ambientTemperature);
    box.solve();

    QVERIFY(std::fabs(box.heat(0)) < 1.0e-6);
    QVERIFY(std::fabs(box.heat(1)) < 1.0e-6);
}

//! Grey spheres with very different areas, whose matrix is far from symmetric.
void TestSolverRadiation::spheres()
{
    const double emissivity1 = 0.5;
    const double emissivity2 = 0.3;

    RadiationModel spheres;
    spheres.addSphere(0,1.0,1,true);
    spheres.addSphere(1,2.0,2,false);
    spheres.build();
    spheres.setRadiation(0,emissivity1);
    spheres.setRadiation(1,emissivity2);
    spheres.setTemperature(0,hotTemperature);
    spheres.setTemperature(1,ambientTemperature);
    spheres.solve();

    const double areaRatio = spheres.area(0) / spheres.area(1);
    const double expected = (emission(hotTemperature) - emission(ambientTemperature))
                          / (1.0/emissivity1 + areaRatio*(1.0/emissivity2 - 1.0));
    compare(spheres.heat(0),-expected,0.02,"inner sphere");
    compare(spheres.heat(1),expected*areaRatio,0.04,"outer sphere");
}

//! Two black unit squares one unit apart, each has 0.1998 of the view of the other one.
void TestSolverRadiation::parallelPlates()
{
    RadiationModel plates;
    plates.addRectangle(0,{0,0,0},{1,0,0},{0,1,0},4);
    plates.addRectangle(1,{0,0,1},{0,1,0},{1,0,0},4);
    plates.build();
    plates.setRadiation(0,1.0);
    plates.setRadiation(1,1.0);
    plates.setTemperature(0,hotTemperature);
    plates.setTemperature(1,ambientTemperature);
    plates.solve();

    const double expected = emission(hotTemperature) - emission(ambientTemperature);
    compare(plates.heat(0),-expected,0.005,"hot plate");
    compare(plates.heat(1),0.1998*expected,0.02,"cold plate");
}

//! Small hot plate behind a large one. Nodes of the large plate are farther from the patch than those of the
//! hot plate, but it still hides it.
void TestSolverRadiation::hiddenPlate()
{
    RadiationModel plates;
    plates.addRectangle(0,{-0.1,-0.1,0},{0.2,0,0},{0,0.2,0},1);
    plates.addRectangle(1,{-5,-5,0.5},{0,10,0},{10,0,0},1);
    plates.addRectangle(2,{-0.1,-0.1,1},{0,0.2,0},{0.2,0,0},1);
    plates.build();
    for (uint i=0;i<3;i++)
    {
        plates.setRadiation(i,1.0);
        plates.setTemperature(i,i == 2 ? hotTemperature : ambientTemperature);
    }
    plates.solve();

    QVERIFY2(std::fabs(plates.heat(0)) < 1.0e-6,qPrintable(QString("hidden plate gives %1 W/m^2").arg(plates.heat(0))));
}

void TestSolverRadiation::openPlate()
{
    RadiationModel plate;
    plate.addRectangle(0,{0,0,0},{1,0,0},{0,1,0},3);
    plate.build();
    plate.setRadiation(0,0.8,3);
    plate.setTemperature(0,hotTemperature);
    plate.solve();

    compare(plate.heat(0),-0.8*(emission(hotTemperature) - emission(ambientTemperature)),1.0e-6,"plate");
}

void TestSolverRadiation::heatedWall_data()
{
    QTest::addColumn<double>("emissivity1");
    QTest::addColumn<double>("emissivity2");
    QTest::addColumn<uint>("patchSize");

    QTest::newRow("black") << 1.0 << 1.0 << 1u;
    QTest::newRow("black, larger patches") << 1.0 << 1.0 << 2u;
    QTest::newRow("grey") << 0.5 << 0.3 << 2u;
}

//! Wall warming up by heat, which it can lose only by radiation. Radiation has to follow its temperature.
void TestSolverRadiation::heatedWall()
{
    QFETCH(double,emissivity1);
    QFETCH(double,emissivity2);
    QFETCH(uint,patchSize);

    const double heat = 2000.0;            // [W], area is 1 m^2
    const double initialTemperature = 400.0;
    const uint nTimeSteps = 60;
    const double timeStepSize = 20.0;

    RadiationModel box;
    box.addBox(1);
    box.build();
    box.setRadiation(0,emissivity1,patchSize);
    box.setRadiation(1,emissivity2,patchSize);
    box.setHeat(0,heat,initialTemperature);
    box.setTemperature(1,ambientTemperature);
    box.setCoupled(R_PROBLEM_HEAT,1);

    RTimeSolver &timeSolver = box.model.getTimeSolver();
    timeSolver.setEnabled(true);
    timeSolver.setTimeMarchApproximation(R_TIME_MARCH_BACKWARD);
    timeSolver.setTimes(RTimeSolver::findTimesVector(nTimeSteps,0.0,timeStepSize));
    timeSolver.setInputNTimeSteps(nTimeSteps);
    timeSolver.setInputStartTime(0.0);
    timeSolver.setInputTimeStepSize(timeStepSize);
    timeSolver.setOutputFrequency(0);
    box.solve();

    const double emissivity = 1.0 / (1.0/emissivity1 + (1.0/emissivity2 - 1.0)/5.0);
    double expected = initialTemperature;
    const uint nSteps = 12000;
    for (uint i=0;i<nSteps;i++)
    {
        const double flux = heat - emissivity * (emission(expected) - emission(ambientTemperature));
        expected += flux * double(nTimeSteps) * timeStepSize / double(nSteps) / (shellThickness*shellDensity*shellCapacity);
    }
    QVERIFY2(std::fabs(box.temperature(0) - expected) < 2.0,
             qPrintable(QString("temperature %1 K, expected %2 K").arg(box.temperature(0)).arg(expected)));
}

void TestSolverRadiation::heatedWallBalance_data()
{
    QTest::addColumn<double>("initialTemperature");
    QTest::addColumn<double>("emissivity1");
    QTest::addColumn<double>("emissivity2");

    QTest::newRow("warmer") << 400.0 << 1.0 << 1.0;
    QTest::newRow("hotter than the balance") << 900.0 << 1.0 << 1.0;
    QTest::newRow("grey") << 300.0 << 0.5 << 0.3;
}

//! Steady temperature of a wall which can be cooled only by radiation. Fixed radiation would have no solution.
void TestSolverRadiation::heatedWallBalance()
{
    QFETCH(double,initialTemperature);
    QFETCH(double,emissivity1);
    QFETCH(double,emissivity2);

    const double heat = 2000.0; // [W], area is 1 m^2

    RadiationModel box;
    box.addBox(1);
    box.build();
    box.setRadiation(0,emissivity1);
    box.setRadiation(1,emissivity2);
    box.setHeat(0,heat,initialTemperature);
    box.setTemperature(1,ambientTemperature);
    box.setCoupled(R_PROBLEM_HEAT,60);
    box.solve();

    const double emissivity = 1.0 / (1.0/emissivity1 + (1.0/emissivity2 - 1.0)/5.0);
    const double expected = std::pow(heat/(emissivity*sigma) + std::pow(ambientTemperature,4),0.25);
    compare(box.heat(0),-heat,1.0e-4,"heat");
    compare(box.temperature(0),expected,0.003,"temperature");
}

void TestSolverRadiation::radiatingFace_data()
{
    QTest::addColumn<bool>("fluid");
    QTest::addColumn<double>("conductivity");

    QTest::newRow("solid") << false << 2.0;
    QTest::newRow("solid, low conductivity") << false << 0.05;
    QTest::newRow("fluid") << true << 2.0;
    QTest::newRow("fluid, low conductivity") << true << 0.05;
}

//! Heat conducted through a column is radiated by its top. The top is a face of the volume and has no thickness.
void TestSolverRadiation::radiatingFace()
{
    QFETCH(bool,fluid);
    QFETCH(double,conductivity);

    const double emissivity = 0.8;
    const double length = 0.2;
    const uint n = 4;

    RadiationModel column;
    column.addColumn(n,length);
    column.build();
    for (uint k=0;k<n;k++)
    {
        const uint i = 4*k;
        TurbulentFlowModels::addHexahedron(column.model,{i,i+1,i+2,i+3,i+4,i+5,i+6,i+7});
    }
    RMaterial material(fluid ? RMaterial::Gas : RMaterial::Solid);
    material.setName("Column");
    material.add(materialProperty(RMaterialProperty::Density,1.0));
    material.add(materialProperty(RMaterialProperty::HeatCapacity,1000.0));
    material.add(materialProperty(RMaterialProperty::ThermalConductivity,conductivity));
    material.add(fluid ? materialProperty(RMaterialProperty::DynamicViscosity,1.0e-5)
                       : materialProperty(RMaterialProperty::Emissivity,emissivity));
    column.model.getVolume(0).setName("Column");
    column.model.getVolume(0).setMaterial(material);

    column.setRadiation(1,emissivity,1,0.0);
    column.setTemperature(0,hotTemperature);
    column.setCoupled(fluid ? R_PROBLEM_FLUID_HEAT : R_PROBLEM_HEAT,60);
    column.solve();

    double lower = ambientTemperature;
    double upper = hotTemperature;
    for (uint i=0;i<100;i++)
    {
        const double middle = 0.5*(lower + upper);
        const bool tooHot = emissivity*(emission(middle) - emission(ambientTemperature)) > conductivity*(hotTemperature - middle)/length;
        (tooHot ? upper : lower) = middle;
    }
    compare(column.temperature(1),lower,1.0e-4,"temperature");
    compare(column.heat(1),-conductivity*(hotTemperature - lower)/length,1.0e-3,"heat");
}

//! View factors written by older versions are wrong, they have to be computed again.
void TestSolverRadiation::oldViewFactorsAreNotUsed()
{
    RadiationModel box(R_RADIATION_RESOLUTION_LOW,false);
    box.addBox(1);
    box.build();
    box.setRadiation(0,1.0);
    box.setRadiation(1,1.0);
    box.setTemperature(0,hotTemperature);
    box.setTemperature(1,ambientTemperature);
    box.solve();

    const double expected = (emission(hotTemperature) - emission(ambientTemperature)) / 5.0;
    compare(box.heat(1),expected,0.005,"cold sides");

    // Nothing is seen in the file, so its use can be recognized.
    const QString fileName = RRadiationSetup::findRecentViewFactorMatrixFile(box.viewFactorFile(),0);
    RViewFactorMatrix viewFactors;
    viewFactors.read(fileName);
    QVERIFY(viewFactors.getHeader().getVersion() == RViewFactorMatrix::version);
    for (uint i=0;i<viewFactors.size();i++)
    {
        viewFactors.getRow(i).getViewFactors().clear();
    }
    viewFactors.write(fileName);

    box.solve();
    compare(box.heat(1),0.0,0.0,"cold sides with view factors from the file");

    // The same file of an older version.
    viewFactors.write(fileName);
    QFile file(fileName);
    QVERIFY(file.open(QIODevice::ReadOnly));
    QByteArray content = file.readAll();
    file.close();
    const QByteArray version = RViewFactorMatrix::version.toString().toUtf8();
    QVERIFY(content.indexOf(version) >= 0);
    content.replace(content.indexOf(version),version.size(),"1.5.2");
    QVERIFY(file.open(QIODevice::WriteOnly));
    file.write(content);
    file.close();

    box.solve();
    compare(box.heat(1),expected,0.005,"cold sides with view factors of an older version");
}

QTEST_GUILESS_MAIN(TestSolverRadiation)
#include "tst_solver_radiation.moc"
