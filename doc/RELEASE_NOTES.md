## Version 1.3.0

### Compatibility

- Requires range-model-lib v1.4.0. TetGen input parameters are no longer set by
  **RSolverMesh**

### Improvements

#### Second order elements

- **RSolverHeat**, **RSolverStress** and **RSolverPotential** compute with second order
  elements: 10-node tetrahedra, 6-node triangles and 3-node lines
- **RSolverGeneric** new `supportsSecondOrder()`: solvers which do not support second order
  elements compute with first order elements made of corner nodes, and values of their node
  variables in the middle of edges are interpolated afterwards
- **RSolverMesh** keeps the element order of the model when it generates a new mesh
- **RSolverStress** stores stresses of models with second order elements on nodes: each
  volume element finds its stress at its nodes and nodes take the mean of their elements.
  Models with first order elements keep stresses on elements
- **RSolverHeat** spreads the load of surface convection with shape functions instead of
  equal shares. The result is the same for first order elements

#### Turbulent flow

- **RSolverFluid** new zero-equation turbulence model (Chen and Xu), selected by
  `RFluidSetup::setTurbulenceModel()`. Elements at walls take the viscosity which gives the wall
  shear stress of Spalding's law of the wall. Turbulent viscosity is stored on elements and
  `y+` on wall nodes
- **RSolverFluid** new k-epsilon turbulence model, computed by new class **RKEpsilonModel**.
  Turbulent kinetic energy and its dissipation rate are stored on nodes, recovered on restart
  and included in the convergence test and in the convergence file
- **RSolverFluid** logs inflow and outflow when a task group is finished and warns when they
  differ by more than 5 %. New `RSolverGeneric::finishTask()` is called at that time
- **RSolverFluid** warns when flow is computed as laminar and its Reynolds number, found from local
  velocity and distance to the nearest wall, is above 2300
- **RTurbulentMixing** new class adds mixing by eddies to **RSolverFluidHeat** and
  **RSolverFluidParticle**, with turbulent Prandtl number 0.85 and turbulent Schmidt number 0.7.
  Nodes of walls with prescribed temperature or concentration are solved as the fluid next to the
  wall, and the flux enters them through the resistance of Kader's law of the wall. Results contain
  values of the wall itself, also where it is heated by a heat condition or radiation. Turbulence
  models do not change heat and contaminants of laminar flow
- **RWallDistance** new class finds distance to the nearest of many triangles
- Added unit tests `tst_solver_fluid_turbulence`, `tst_solver_fluid_k_epsilon` and
  `tst_turbulent_mixing`

#### Laminar flow

- **RSolverFluid** converges in fewer passes. Steady channels need 6 to 11 passes at Reynolds
  numbers from 1 to 2000. It was 30 at 1, and from 30 up the residual hardly fell in 50 passes:
  - the matrix carries dynamic viscosity as the residual does. It was multiplied by density
  - a steady laminar flow is damped by a mass term in the matrix, see `findPseudoTimeDamping()`.
    It follows the residual and does not change the solution. This replaces the damping by the
    wrong viscosity, which was needed before (see *Fluid Jacobian defects* in version 1.2.0)
  - the matrix of a transient analysis is taken at the end of the time step as the residual is,
    for all time march approximations. Central difference had only half of the stiffness
- **RSolverFluid** PSPG stabilization parameter is found from velocity of the element, which is not
  taken lower than the stream velocity, and is limited by the time step in a transient analysis, see
  new `findPressureStabilization()`. Results of all flow computations change slightly
- **RSolverFluid** units of the solver follow the densest fluid instead of an average over elements
- Added unit test `tst_solver_fluid_laminar`

#### Interface of two fluids

- **RInterfaceModel** new class tracks the interface between two immiscible fluids on a fixed mesh
  by a conservative level set:
  - volume fraction is carried by flux-corrected transport and stays between 0 and 1. A time step is
    divided into as many steps as the flow needs
  - the interface is kept about three elements thick by compression along its normal
  - volume of each fluid follows the flow through boundaries, also when the computed flow is not
    exactly divergence free
  - `findCurvature()` fits a quadratic function to the distance from the interface around each node.
    Curvature of cylinders and spheres is within 3 % with 8 elements per radius
  - curvature can be found also only from points where the middle of the interface crosses edges.
    Outer layers of a moving interface stay behind its middle, and curvature with them, which slows
    down waves. `RSolverFluid` uses a mean of both ways for fluids of similar density. Under a gas,
    where the first one is accurate enough, it stays alone
  - only linear tetrahedra are supported, and the fraction has to be given where fluid enters
- **RSolverFluid** computes flow of two immiscible fluids. It is selected by
  `RFluidSetup::setInterfaceTracking()`:
  - the two fluids are found from materials of volumes, which say where each of them is at the
    beginning. Flow has to be transient and laminar
  - surface tension given by `RFluidSetup::setSurfaceTension()` is a force spread over the interface,
    which pressure can balance exactly where curvature is constant.
  - the interface is perpendicular to walls, or has the angle given by the new boundary condition
    `R_BOUNDARY_CONDITION_CONTACT_ANGLE`, measured in the denser fluid. It can change in time
  - contact angle sets the direction of the interface where it touches the wall, whatever its thickness
    there is. Nodes on the wall itself have a small weight, because the interface keeps its old angle on
    them while a drop moves
  - contaminant dispersion is refused with an error, as it would use the material a volume had at the
    beginning
  - the interface moves in every pass. Density of an element is the mean of both fluids, viscosity
    the mean of their resistances `1/mu`, and weight is the one which pressure can balance, so layers at
    rest do not move
  - elements are divided where the middle of the interface passes through, see `findSharpFraction()`.
    Density spread over the thickness of the interface would slow down waves between fluids of similar
    density. Under a gas, where it does not matter, density stays spread
  - *Pressure (implicit)* follows the weight of both fluids above each point of the opening
  - fluid which enters through an opening is the one which was there at the beginning, or the one given
    by the new boundary condition `R_BOUNDARY_CONDITION_VOLUME_FRACTION`, which can change in time
  - the interface slides along walls with friction with the velocity the fluid has one element away,
    see `findInterfaceVelocity()`. The flow itself does not slide
  - volume fraction of the denser fluid is stored on nodes as `R_VARIABLE_VOF` and recovered on restart.
    Its change is included in the convergence test and in the convergence file, and volumes of
    both fluids are logged
  - a warning is shown when the time step is too long for waves on the interface, driven
    by gravity or by surface tension
- **RSolverFluidHeat** computes heat transfer in two fluids with a moving interface:
  - capacity of an element is divided between the fluids by their volume. Conductivity across the
    interface is the one of layers of both fluids, along it the one of both fluids next to each other
  - nodes on the interface start with the temperature which keeps heat of both fluids
  - `balanceHeat()` returns heat which the fluids lose or gain only because the interface passes nodes.
    Hot water falling into cold air lost 3.4 % of its heat without it, and 0.3 % with it
  - density, viscosity and thermal properties of both fluids follow the computed temperature
- **RFluidPair** new class finds the two fluids in volumes of a model and how the interface divides
  elements. Volumes have the same fluid if all properties needed by the solved problems are the same
- Added unit tests `tst_interface_model` and `tst_solver_fluid_interface`, which compares a collapsing
  column of water with measurements of Martin and Moyce (1952), and
  cylindrical and round drops, drops on walls with given contact angles and waves on the interface
  with theory

#### Model records

- Records of time steps have 8 digits in their file names. When a solution is restarted,
  records of older versions with 5 digits are renamed
- Updating records when a solution is restarted does not change the model file
- Added unit test `tst_records`

### Bug fixes

- All solvers of equations stop with an error when they should compute wedge or hexahedral elements
  (`R_ELEMENT_WEDGE1`, `R_ELEMENT_HEXA1`), see new `RSolverGeneric::checkElementTypes()`. These
  elements have no shape functions, so they were left out and results were zero without any warning.
  Added unit test `tst_solver_element_types`
- **RSolverFluid** pressure of *Pressure (implicit)* is interpolated over elements of the opening. Each node
  used its own depth only, so gravity pushed a fluid at rest through a vertical opening
- **RSolverStress** von Mises and normal stress of volume elements are zero where stress is the same
  in all directions, such as in a uniformly heated part held on all sides. They could be NaN, the
  square root of a negative rounding error, and the solution could then fail with
  `Condition failed 'minDisplayValue <= maxDisplayValue'`
- **RSolverFluidHeat** shares the computed temperature of elements, and properties of the fluid follow it.
  Only the initial temperature was shared, so density in `RSolverFluid` never changed and the flow was
  not buoyant. A restarted analysis starts with temperature of the last results. Flow in a cavity with
  a hot and a cold wall agrees with published results (de Vahl Davis, 1983) within 2 %
- **RSolverFluidHeat** computes only fluids, see new `findComputableElements()`. Solid volumes and faces with a
  heat condition were included too. Their nodes had no equation, and their temperature became zero or the solid
  was solved twice
- **RSolverFluidHeat** keeps the temperature which coupled walls had at the beginning of a time step. Repeated
  solves of the step replaced it, so fluid at walls was heated without taking the heat from the solid. Heat
  of a solid and two fluids is now kept within 0.5 %, the error was 11 % in the same test
- **RSolverHeat** takes heat of the fluid at the temperature which the wall has at the end of the time step, with
  all time march approximations. With central and forward difference the solid used the temperature from the
  beginning of the step too, so it never gave the heat which the fluid took, and central difference diverged
- **RSolverFluidHeat** warns when heat given by the solid and heat taken by the fluid differ by more than 1 %
  in two time steps in a row, in the last one or in a steady-state analysis. New
  `RSolverGeneric::finishTimeStep()` is called once all tasks of a time step are finished
- **RSolverHeat** natural convection agrees with the exact solution of a cooled column:
  - gravity is scaled with the model. Heat transfer coefficient was correct only for models with the largest
    dimension of 1 m. It was 56 % of the correct one at 10 cm, and too large above 1 m
  - temperature of the wall is found from nodes. On surfaces without thickness, such as faces of volumes,
    it stayed at its initial value
  - a task group repeats the solve until temperature stops changing. It always ended after the first one
  - heat transfer coefficient in results is the one which was solved with
  - a steady-state analysis warns when it was solved only once and the coefficient at the computed temperature
    differs by more than 1 %, see new `RSolverGeneric::finishSteadyState()`
- **RSolverHeat** heat flux on cooled surfaces without thickness is found from the computed temperature of the
  surface, for all kinds of convection. Initial temperature was used
- Added unit test `tst_solver_convection`
- **RSolverRadiativeHeat** agrees with textbook cases, several errors were corrected:
  - radiation is found from the last computed temperature. It stayed at the temperature from the start of
    the analysis, so it did not change when a wall became hotter. Temperature computed by
    **RSolverFluidHeat** is used as well
  - all elements of a patch get heat of the patch per area. It was divided by their number
  - the system is solved for radiosity by GMRES. It was solved for heat by conjugate gradients, although
    its matrix is not symmetric, and emissivity 0 had no solution
  - convergence value of the task group is respected
- **RHemiCube** view factors contain surfaces which reach behind the plane of the patch, such as walls at
  corners of a box, and a near surface always hides a far one. Rays go through centers of pixels.
  View factors are also computed several times faster
- **RSolverHeat** and **RSolverFluidHeat** include the change of radiation with temperature, see new
  `RSolverGeneric::findRadiationCoefficient()`. Radiation was a fixed heat, so a steady-state analysis
  diverged when a surface was cooled only by radiation
- View factor files written by older versions are computed again
- Added unit test `tst_solver_radiation`
- **RMatrixSolver** compares the residual with the right hand side. It was compared with
  `||A||*||x|| + ||b||`, which can be larger by many orders, so iterations could end with an
  error of several percent. Iterations also end when the residual is as small as rounding
  errors allow
- **RSolverFluidHeat** heat conditions and radiative heat on surfaces enter the fluid as a flux through
  the surface. They were taken as a source in the volume around it, so most of the heat was lost, and
  the result depended on the mesh. Heated nodes are not damped in a transient analysis
- **RSolverFluidHeat** finds the Peclet number from thermal diffusivity. Conductivity was used
  instead, which removed almost all SUPG stabilization in gases, so temperature could grow without
  limits. A stabilization term which multiplied the sum of absolute temperatures was removed.
  In a transient analysis nodes hotter or colder than all of their neighbors are damped, and so are
  temperature differences on free boundaries with backflow. Element matrices of elements with more
  integration points are summed over all of them
- **RSolverGeneric** `findBoundaryFaces()` was moved here from **RSolverFluidParticle**
- **RMatrixSolver** GMRES allocates its vectors when they are needed first, instead of all in
  advance. The number of inner iterations is reduced when they would take more than a quarter of
  the physical memory, see new `findNInnerIterations()`, but not below 10
- **RMatrixSolver** warns when it stops with an error above its convergence value
- **RMatrixSolver** conjugate gradients do not end when the residual stays the same for one
  iteration, and do not limit their dot products by a fixed number, which slowed them down when
  values of the matrix were small. New `RIterationInfo::hasStagnated()` is separated from
  `hasConverged()` and ends only GMRES
- Prescribed temperatures, electric and velocity potentials and particle concentrations were
  replaced on nodes an entity with the condition shares with an entity without it. Every
  entity carries a default environment temperature, which on the first run could overwrite,
  for example, the fixed temperature of the edges of a face. Boundary conditions now take
  precedence over initial and environment values at nodes
- **RSolverFluidParticle**, **RSolverFluidHeat**, **RSolverHeat** and **RSolverAcoustic** solved
  several times in one time step, in an iterated task group, advanced the solution by a whole time
  step each time. Every solve now starts from the end of the previous time step, the first three
  using new `restorePreviousTimeStep()` of **RSolverGeneric**
- **RSolverFluid** in a transient analysis limits the SUPG stabilization parameter by the time
  step. It outgrew the inertia in nearly still fluid, where turbulent flow grew without limits.
  Inertia in the residual is integrated the same way as in the matrix, and acceleration of the
  previous time step does not enter the first iteration of the next one, so iterations of
  a time step converge
- **RSolverFluid** SUPG stabilization had the pressure gradient with the opposite sign than the
  convection. It added numerical diffusion which slowed down recirculating flow, and a part of
  the flow rate was missing at outflows. Results of all flow computations change, most in
  recirculating turbulent flow on coarse meshes
- **RSolverAcoustic** ignored the initial velocity potential in a transient analysis
- **RSolverFluidParticle** removed particles wherever the computed velocity was not exactly
  divergence free, so that concentration stopped advancing down the stream. The divergence sink
  and SUPG are replaced by discrete upwinding with lumped mass: concentration stays between its
  initial and prescribed values, and time steps too long for the chosen time marching are solved
  more implicitly. Upwinding is first order accurate, so sharp fronts are smeared over several
  elements, less on a finer mesh
- Added tests of repeated solves, uniform concentration and a travelling front to
  **tst_solver_fluid_particle**, and of transient repeated and coupled solves to
  **tst_solver_heat_coupling**, **tst_solver_acoustic** and **tst_solver_stress**
- Added unit test `tst_solver_fluid_heat`

---

## Version 1.2.1

### New features

#### Support reaction totals

- **RSolverStress** finds the total reaction force of every support (each entity
  with a Displacement, Normal displacement or Roller boundary condition) after a
  static or transient solution, together with the total applied load. Both are
  stored in the model results in SI units (`RModel::getSupportReactions()`,
  `getAppliedLoad()`), so they are saved with each result record, and printed in
  the log so that equilibrium can be checked. Modal analysis clears them. Requires
  range-model-lib which saves them in model files. The reaction is K*u - f, so it
  is correct on nodes which are both loaded and held, and the thermal expansion
  load does not show up in it. A node held by several supports splits each held
  direction among the supports which hold it. In dynamic analysis inertia and
  damping forces are not included

### Improvements

#### Includes

- `rsolver.h` forward declares `RModel` and `RSolverGeneric` instead of including
  their headers, and unused includes are removed from `rsolverfluidparticle.h` and
  source files. Tests include `<QTest>` instead of the larger `<QtTest>`. Code that
  received these headers through this library has to include them directly

---

## Version 1.2.0

### Improvements

#### Fluid solver convergence and iteration

- **RSolverFluid** now reports convergence; `hasConverged()` used to always
  answer no, so a task group with a flow task ran its full iteration count.
  Both of these must hold:
  - the relative Newton increment `||dv|| / ||v||` and `||dp|| / ||p||`
    (logged as `Convergence-V` / `Convergence-P`) is below the task group
    convergence value
  - the residual has fallen to a tenth of its value at the first pass of the
    same solve (each time step is a solve). This catches nearly singular
    systems - no pressure reference, or a mesh too coarse for the Reynolds
    number - which take tiny steps without converging. The tenth is fixed, so
    a loose convergence value cannot disable it; a slowly converging model may
    run its full iteration count, as before. Ratio and target are logged
- The increments replace the signed difference of field norms, which was
  neither positive nor dimensionless. Both norms are taken inside the
  downscaling bracket, so no scale factor is needed and the separate pass over
  the nodes is gone. The convergence graph now falls monotonically
- At least two passes are taken before convergence is reported, so a field
  that has not moved yet (no inflow, first assembly) is not taken as converged.
  The log prints the group target and marks the iteration that reached it
- **RSolverGeneric::run()** takes the task group convergence value as a third
  argument, passed down by **RSolver::runProblemTask()**
- **RSolverFluid** damps its step as `x += omega * dx`, since its matrix is not
  the exact derivative of the residual. `omega` starts at `1` each solve, is
  halved (floor `0.1`) after a pass that raises the residual by more than
  2 % and grows by a quarter after one that lowers it; it is logged as
  `Relaxation`. A run that never overshoots behaves as before. The 2 %
  tolerance avoids stalling on the normal pass-to-pass wander (without it, and
  a `0.01` floor, a run settled at residual ratio `0.48` instead of `0.17`).
  On the reference transient model the residual of the first step, which used
  to climb `2.79`, `3.05`, `3.07`, now retreats to `omega = 0.5` on the second
  pass and descends to `2.48` by the tenth (`3.07` before)
- The residual is computed once per pass in `updateResidualAndRelaxation()` and
  reused by the convergence test and statistics
- `Tsupg`, `Tlsic` and the element length along the flow are evaluated at the
  field being solved rather than at the previous time step velocity, so in
  transient runs the stabilisation no longer lags behind the flow

#### Fluid Jacobian verification

- **RSolverFluid::verifyJacobian()**, enabled by `--verify-jacobian` on the
  solver command line, compares the assembled matrix with a central finite
  difference of the residual (the exact Newton matrix is `-db/dx`, since the
  solver applies `x += dx` from `A*dx = b`). It runs once and reassembles the
  system twice per unknown, so it is meant for meshes of a few elements
- It reports, per block (velocity/velocity, velocity/pressure,
  pressure/velocity, pressure/pressure), the min, median and max ratio of
  assembled to measured entries, grouped so that distinct factors and their
  entry counts stand out, plus the largest disagreement with its node and
  component. A ratio of `1` throughout means the block is correct
- During the sweep the stabilisation parameters, element length, pass counter
  and mesh-changed flag are frozen (the matrix carries no derivative of them,
  and reassembly must not rebuild or resize the system), while the nodal
  acceleration is refreshed for each perturbed assembly (`prepare()` does not
  recompute it, which would drop the whole time-derivative term)
- The difference step is about the cube root of machine epsilon. At `1.0e-7`
  cancellation made the pressure/pressure block of a model at rest read `1.025`;
  it now reads `1`

#### Fluid Jacobian defects - diagnosed, not applied

The check shows four fluid matrix terms that are not the derivative of the
residual. Each correction was written, verified with the check and measured;
**none is applied**, because each makes the iteration worse in practice:

- **Viscous coefficient:** the matrix carries `ro * u`, the residual `u`. On a
  steady model at rest the velocity/velocity block reads exactly `1e+06` (the
  density in solver units) - for water the matrix is a million times too stiff
  in the viscous directions, which is why steady-state models crawl
- **Mass terms:** the matrix uses a consistent mass `ro*iNiN` and consistent
  SUPG mass, the residual a lumped one (`mvScale*ax[m]`, `ctvScale*ax[m]`)
- **PSPG acceleration term:** the same mismatch in `bteScale`
- **Theta weighting:** the matrix scales spatial terms by `alpha*dt`, the
  residual by `dt`, so under the default central difference march the
  velocity/velocity block reads `0.5`

With all four corrected every block reads `1` (bar convective linearisation
scatter), yet:

| configuration | steady-state | reference transient step, 10 passes |
|---|---|---|
| **as shipped** | monotone, no rise in 498 passes | `3.03` |
| viscous and mass corrected | **oscillates - 119 rises in 258 passes**, residual up 75 % on the second pass | `0.557` |
| plus the theta correction | - | `1.96` |
| plus the PSPG mass correction | - | `155`, climbing |

The corrected Jacobian is much softer and the first Newton step overshoots by
three quarters. Slower relaxation growth (`1.05`, `1.02`) made it worse, and a
backtracking line search cost more passes than it saved. The system is
convection dominated with an indefinite true Jacobian, so the wrong terms act
as stabilisation: **a more exact Jacobian is not automatically a better
iteration matrix here.** Applying the corrections needs a residual line search
cheap enough to try several step lengths per pass, which the current structure
cannot do since the residual is only available from a full `prepare()`.

Separately, the general (non-tetrahedral) path writes its mass as
`me[m][m] = ro*N[m]*N[n]` inside the `n` loop, so the last `n` wins: hexahedral
transient models assemble a meaningless mass matrix. Tetrahedral models are
unaffected.

#### Magnetostatic solver

- **RSolverMagnetostatics** evaluates the field by the **Biot-Savart law**
  instead of assembling `laplace(B) = -u0 * curl(J)`, which had no boundary
  condition, so every model was singular and the field level was set by the
  iteration rather than the physics. There is now no system to solve:
  `assemblyMatrix()` and the matrix solver setup are gone; `RSolverGeneric::u0`
  is used as before
- The per-element constant current density is integrated in closed form:
  tetrahedra reduce to their faces by the gradient theorem (edge logarithms
  plus face solid angle), surface triangles are sheet currents
  `J * thickness`, quadrilaterals are split into two triangles, and two-node
  segments are straight wires carrying `J * cross area`. Beyond twice the
  longest element edge a degree-two rule is used (3 points on a triangle, 4 on
  a tetrahedron), beyond six times the midpoint rule; the error summed over a
  conductor stays below `1e-4` of the peak field at every node
- Nodes on a volume conductor surface get the (continuous) surface field. On a
  line or surface conductor, where the field is singular, a regularised value
  is returned: a segment contributes nothing on its own line, and a sheet's
  edge logarithm is omitted at nodes on that edge
- **Surface and line entities now carry current** (previously volumes only),
  and **every node receives a field**, including nodes of surface, line and
  point entities (previously unknowns with a zero diagonal) and of a mesh
  around the conductor carrying no current
- Current density is used per element as stored instead of being averaged to
  nodes and interpolated back, which smeared it across conductor edges.
  Elements below `1e-10` of the largest current density (e.g. air beside
  copper) are skipped; with no current the log says so and the field is zero
- Cost is nodes times current-carrying elements; nodes are processed in
  parallel blocks of 64 so each source element is read once per block. On
  `120 000` tetrahedra and `24 000` nodes the evaluation dropped from about 6.4
  to 2.2 s (midpoint rules only) and the full run takes about 5 s on 14 threads
- Only the modelled current contributes: the leads closing an open current path
  between electrodes of an electrostatic model are not included
- Unit tests in `tst_solver_magnetostatics` check the closed forms against
  high-order Gauss-Legendre quadrature, field continuity at tetrahedron
  vertices, edges and faces, the jump across a current sheet, the quadrature
  rules against the closed form over a bar, a bar near and far against direct
  integration and the finite wire formula, a wire, a strip, and an
  electrostatics task driving a magnetostatics one

#### Conjugate heat transfer at fluid walls

- *Forced convection* on a wall between a meshed solid and a meshed fluid now
  couples **RSolverHeat** and **RSolverFluidHeat** directly instead of feeding
  the flat plate correlation an average of the fluid element behind the wall,
  most of whose nodes lie on the wall: the velocity came out as a fraction of
  the off-wall node (zero where it sat on another wall, leaving the wall
  unconvected) and the fluid temperature was pulled towards the wall's
- **RSolverFluidHeat** holds the wall nodes at the solid temperature from the
  heat solver (insulated before the first heat solve) and publishes per wall
  element a heat transfer coefficient `k * G` - the first fluid element
  conductance, `G` being the sum of the off-wall node shape function
  derivatives along the wall normal (the reciprocal element height for a
  tetrahedron) - and a reference temperature reproducing the heat entering the
  fluid at the wall nodes, taken from the fluid system residual. Using the first
  element gradient instead missed the unit test interface temperature by 1.5 K.
  Before the first heat solve the reference temperature is the
  gradient-weighted temperature of the off-wall nodes
- **RSolverHeat** applies the pair as a *Simple convection* condition. The
  correlation, with the configured *Fluid temperature* and *Velocity*, is used
  only on elements no fluid heat result covers (no meshed fluid, or the first
  coupled pass); the log reports per entity which is in use and on how many
  elements
- The wall temperature passed to the fluid is **Aitken** relaxed, bounded to
  `[-100, 100]` and restarted each task run. Plain alternation contracts by
  `(h - S) / (Ks + h)` per pass (`h` first element, `S` whole fluid, `Ks` solid
  conductance), close to one for a poor conductor against a resolved fluid:
  the unit test needs about 160 passes without relaxation and 5 with it
- While coupled, both solvers report `||dT|| / ||T||` as convergence; otherwise
  they stay unconditionally converged, so a group with only an uncoupled heat
  task ends after one iteration. **RSolverFluidHeat** writes the relative change
  to its convergence file instead of the difference of field norms
- Coupling data is shared in SI units under
  `RSolverFluidHeat::wallHeatTransferCoefficientKey`,
  `RSolverFluidHeat::wallFluidTemperatureKey` and
  `RSolverHeat::solidNodeTemperatureKey`. Wall pairing moved to
  **RSolverFluidHeat::findWallElements()** and covers only walls with *Forced
  convection*; `RSolverFluidHeat::fluidNodeTemperatureKey`,
  `fluidNodeVelocityKey`, `RSolverHeat::findFluidTemperature()`,
  `findFluidVelocity()` and `findFluidElements()` are gone.
  **RSolverHeat::getForcedConvection()** is now per element
- **RSolverHeat** solves **solids only**: `findComputableElements()` drops every
  volume whose material **RMaterial::isFluid()** reports as fluid, whatever it
  carries (mercury, carrying an emissivity, used to be conducted as a solid,
  overwriting the fluid heat result). Point, line and surface elements made
  computable only by a condition are dropped where all their nodes touch the
  fluid and not all touch the solid (inlets, outlets); a condition on them the
  fluid heat solver does not read is reported
- **RSolverHeat::checkConvectionInput()** new: a correlated convection value
  that leaves the correlation nothing to work with (zero dynamic viscosity,
  thermal conductivity, hydraulic diameter, density, heat capacity or mean
  velocity) stops the solver naming the component and entity, instead of
  yielding `h = 0` through the **RConvection** division guards
- **RSolverGeneric::generateHeatVector()** and **findElementGroupMeasure()** new,
  spreading the *Heat* boundary condition total `[W]` over the volume, area,
  length or point count of the entity's computable elements (see bug fixes)
- Unit tests in `tst_solver_heat_coupling` check that a heat task leaves a fluid
  carrying every heat property untouched, the parabola of a uniformly heated
  fluid at rest, and the interface temperature of a solid slab against a fluid
  slab - at rest and flowing towards the wall at Peclet number 7 - against the
  closed form within ten coupled passes

#### Acoustic solver

- **RSolverAcoustic** is functional again and no longer flagged *NOT WORKING*:
  - new frequency domain (harmonic) analysis driven by **RAcousticSetup**,
    solving the complex Helmholtz system as a real block system of twice the
    size, one result record per swept frequency
  - the absorbing boundary is assembled as a boundary damping matrix from the
    absorption coefficient instead of being patched onto the solution; the new
    **Acoustic impedance** condition assembles the same term from a specific
    impedance
  - bulk attenuation via the new **Acoustic damping factor** material property;
    the speed of sound may be given directly instead of being derived from
    modulus of elasticity and density - density plus either one makes an
    element computable
  - new results: sound pressure level, acoustic intensity, acoustic phase and
    imaginary velocity potential
  - point entities contribute their lumped boundary terms (previously skipped,
    having no integration points)
- **RSolver::run()** no longer drives a harmonic acoustic analysis through the
  time loop and leaves the time solver setup untouched
- **RSolverGeneric::run()** has a frequency sweep branch for harmonic acoustics,
  like the modal branch; `writeResults()` writes one record per frequency
  regardless of the time solver output frequency
- **RSolverGeneric::findComputableElements()** is now virtual, so a solver can
  define which material properties an element needs
- Added **tst_solver_acoustic** (closed form plane and standing waves in a 1D
  duct) and **doc/acoustic_theory_manual.md** (formulation, user interface and
  two tutorials)

#### Stress and modal analysis

- **REigenValueSolver** replaces the multiple mode method by **subspace
  iteration** with Rayleigh-Ritz projection (projected problem reduced by
  Cholesky of the projected mass and solved by cyclic Jacobi), and the dominant
  mode method by **inverse power iteration** with a Rayleigh quotient. Both
  converge to the lowest eigenvalues and return `lambda` of
  `K*phi = lambda*M*phi` directly. **REigenValueSolverConf** `Arnoldi` and
  `Rayleigh` renamed to `SubspaceIteration` and `InversePowerIteration`
- **RSolverStress** resolves displacement constraints per node:
  **generateLocalConstraints()** collects every constraint `d . u = v` on a node
  and reduces them by Gram-Schmidt to at most three perpendicular held
  directions with their prescribed values (new `nodeConstrainedDirections` and
  `nodePrescribedDisplacement`); the remaining axes complete the frame and stay
  free. As a result:
  - constraints from different entities on one node combine (e.g. a global
    *Displacement* plus a tilted *Roller displacement*) instead of the later
    overwriting the earlier frame and global components being read in a
    foreign local frame
  - prescribed values apply in their own frame, so a non-zero *Normal* or
    *Roller displacement* moves the node by that amount along its direction
  - different values prescribed in the same direction are reported as a
    conflict naming the node, instead of the last one read winning
  - **RSolverGeneric::updateLocalRotations()** is virtual and overridden by the
    stress solver, whose frames come from the constraints
- **RSolverStress** stores individual stress components as results - global
  coordinates for volumes, local element frame for surfaces and lines
- **RSolverGeneric::generateVariableVector()**: a switched-off condition
  component no longer prescribes a value, so *Displacement* can hold one global
  direction and leave the others free
- Added **tst_solver_stress** and **tst_eigen_value_solver**, verifying the
  static bar, von Mises against the stored components, fixed-free bar axial
  modes against `c/(4*L)`, eigenvalues of a small system against the closed
  form, that an entered local direction selects the degree of freedom a roller
  restrains and the reaction is only along it, that constraints from two
  entities combine on a shared node with their prescribed values, and that
  contradicting constraints are reported
- **RSolverStress** transient analysis is now true elastodynamics,
  `M*u'' + C*u' + K*u = f(t)`, replacing the first order march
  `M*u' + K*u = f`, which only relaxed towards the static answer:
  - **Newmark** time integration with the **Hilber-Hughes-Taylor** modification
    (`RStressSetup::hhtAlpha`, `-1/3` to `0`). With alpha zero, gamma is `1/2`
    and beta is half the time-march approximation coefficient, clamped to `1/4`
    as in the acoustic solver. A negative alpha sets `gamma = 1/2 - alpha` and
    `beta = (1 - alpha)^2 / 4`, damping high frequencies. The load of the
    previous step is kept for the `-alpha*f(n)` term; on the first step and
    after a restart the load is taken as constant over the step
  - **Rayleigh damping** `C = alpha_M*M + beta_K*K` from the new optional
    *Rayleigh mass* and *Rayleigh stiffness damping* material properties
  - the **initial acceleration** is solved from `M*a = f - K*u - C*v` on the
    first step; directions without mass get zero
  - optional **lumped mass** (`RStressSetup::lumpedMass`), by HRZ diagonal
    scaling, which stays positive for quadratic elements
  - *Displacement* and the new *Structural velocity* initial conditions are
    applied on the first run (the displacement condition was offered but never
    read before); constrained directions keep no initial velocity
  - new *Structural velocity* and *Structural acceleration* node results. They
    carry the Newmark state to the next step and over a restart. They are
    separate from the fluid *Velocity* so a fluid-structure task flow does not
    mix them
  - the state at the beginning of a time step is kept when a task group runs
    the solver several times within that step
  - **quasi-static** transient type (`R_STRESS_TRANSIENT_QUASI_STATIC`) solves
    `K*u = f(t)` at every step, neglecting inertia
- **RScales** scale factors for the Rayleigh coefficients and the structural
  velocity and acceleration
- **tst_solver_stress** checks a suddenly loaded fixed-free bar against the
  wave solution: twice the static deflection at `t = 2L/c` and zero at
  `t = 4L/c`, with Newmark, HHT and lumped mass. It also checks that Rayleigh
  damping settles the bar to the static deflection, that a quasi-static run
  equals the static solution, that an initial velocity moves the free end with
  that velocity until the wave from the root arrives, and that the velocity and
  acceleration results are stored

#### Contaminant dispersion

- **RSolverFluidParticle** limits a positive *Particle rate* by the maximum
  saturation `c_sat` of **RParticleSetup** as `f * (1 - c / c_sat)`, so
  emission slows as the concentration approaches saturation and stops at it.
  Sinks are not limited. The `c` part is implicit, a reaction term on the
  matrix diagonal lumped like the source so the two cancel exactly at
  saturation, and SUPG weighted like the source. Concentration is still solved
  in `kg/m^3`; values imposed by boundary or initial conditions are not limited
  and are reported with a warning when above saturation. SUPG may still over or
  undershoot near steep fronts
- **RSolverFluidParticle** stores *Relative saturation* `c / c_sat` when the
  maximum saturation is set, and removes it when it is not
- **RSolverFluidParticle** SUPG parameter is limited by the time step,
  `tau = [(2/dt)^2 + (2|v|/h)^2 + 9(4k/h^2)^2]^(-1/2)` (Shakib, Tezduyar);
  steady problems drop the `dt` term, and the factor 9 makes `tau` approach
  `h^2/(12k)`, the limit of the nodally exact 1D parameter, when diffusion
  dominates. It used to be `h/(2|v|)`, unbounded as
  the element Courant number `|v|dt/h` drops, while the SUPG weighted mass term
  kept full strength regardless of `|v|`. With no diffusion to damp it, slow
  and recirculating regions grew spurious concentration ahead of the front.
  Added **tst_solver_fluid_particle** covering saturation and a flow at Courant
  number `~1e-5`, which deviated 100 % from the no flow solution before
- **RSolverFluidParticle** diffusion implemented: `prepare()` takes the
  diffusion coefficient of **RParticleSetup** (scaled as `m^2/s`) instead of
  zero, completing `dc/dt + v.grad(c) - div(D grad(c)) = f`. Without a
  turbulence model it serves as an effective diffusivity. Walls and outflow
  keep the natural zero diffusive flux condition. Tests cover pure diffusion
  (exact linear profile) and 1D advection-diffusion at `Pe = 1` and `Pe = 20`
- **RSolverFluidParticle** assembles the Galerkin advection term in
  skew-symmetric form, `N * ( v . grad(C) + 0.5 * div(v) * C )`, with the
  continuous nodal velocity instead of the element velocity. The discrete flow
  solution is not exactly divergence free, and advection with an element
  velocity, whose normal component jumps across element faces, created energy.
  The unlimited SUPG parameter used to hide this with artificial diffusion;
  once `tau` was limited by the time step, transient runs with a small `dt`
  grew exponentially (checkerboard concentration, residual rising). The face
  contributions now cancel, so advection only moves the contaminant; for a
  divergence free velocity the added term is zero. Added a test on a strongly
  non-solenoidal flow, where the peak went from about 30 to about 1600 when the
  run was doubled and now grows only with the injected mass
- **RSolverFluidParticle** treats flow entering through a free boundary - a
  boundary without *Particle concentration*, typically backflow at a pressure
  outlet - as an inflow of clean fluid through the weak term
  `int( max(-v.n,0) * C * w )` on its surface elements. The advection boundary
  term fed energy into the solution there and the concentration at the outlet
  grew without bound. Outflow and walls are not affected. Added a test with
  flow entering through a free face, which grew to about `2.6e5` before
- **RSolverFluidParticle** supports *Particle flux (unit area)*, the diffusive
  flux `q` entering through a surface (`k grad(C) . n = q`), as the load
  `int( q * w )`, and *Particle mass transfer*, `q = beta * (c_inf - C)`, as the
  lumped term `int( beta * C * w )` with load `int( beta * c_inf * w )`. A
  positive flux is limited by the maximum saturation like the particle rate.
  Both share the surface element with the backflow term (renamed
  `computeSurfaceElement()`), so on an inflow part of the boundary the flux is
  carried by clean incoming fluid. On an internal face between two volumes
  they act as a sheet source; backflow still applies only on the boundary.
  Added tests with pure diffusion from a flux face and from a mass transfer
  face to a face of zero concentration, both reproducing the exact linear
  profile

#### Flow through porous media

- **RSolverPotential** new solver for `R_PROBLEM_POTENTIAL`, which used to
  construct no solver at all. It solves steady Darcy flow of an incompressible
  fluid, `v = -(k/mu) * (grad(p) - rho*g)` with `div(v) = 0`, for the nodal
  pore pressure, and recovers the element Darcy velocity. Permeability comes
  from *Permeability to fluids*, viscosity and density from the material (those
  of the pore fluid), gravity from the *Gravitational acceleration* environment
  condition. Volumes, surfaces with a thickness and lines with a cross area
  conduct flow; the gravity load of surfaces and lines uses the component of
  `g` in their plane or direction
- *Pressure (explicit)* fixes the pressure. *Velocity (inflow)* and
  *Volumetric flow rate (inflow)* are applied as a natural flux
  `int( N * v_in )` on surfaces, the flow rate spread over the area of the
  whole entity; positive flows in. Both are flagged explicit in the boundary
  condition table, so the solver builds its own node book in which only
  *Pressure (explicit)* removes nodes. Faces without a condition are
  impermeable
- A model without *Pressure (explicit)* stops with an error instead of
  running a singular solve
- The system is divided by the largest element `k/mu` before the CG solve.
  Permeabilities down to `1e-20 m^2` would otherwise put the matrix near the
  round-off clamps of **RMatrixSolver**; the solution is unchanged
- Stores *Pressure* (node) and *Velocity* (element); with the time solver each
  step is a separate steady state
- Added **tst_solver_potential**: pressure driven, inflow velocity, volumetric
  flow rate and gravity driven flow through a column, each reproducing the
  exact linear pressure and uniform velocity to `1e-6`; a closed column at rest
  with the exact hydrostatic pressure and zero velocity; and the error for a
  model without a prescribed pressure

### Bug fixes

#### Fluid flow

- **RSolverFluid** evaluated density and dynamic viscosity only on the first
  pass of a solve (`taskIteration == 0`) or after a mesh change. In a task group
  alternating flow and fluid heat the flow therefore kept the properties of the
  initial temperature for the whole group, and a steady-state run never coupled
  the two. Both are now evaluated on every pass from the shared element
  temperature, so a temperature-dependent density drives buoyancy (natural
  convection) through `rho(T)*g` in steady-state and transient runs alike

#### Fluid heat

- **RSolverFluidHeat** assembled conduction (`-k*grad(N).grad(N)`) with the
  opposite sign to advection (`+rho*c*v.grad(T)`), i.e. the flow ran
  backwards: heat was carried upstream and a *Heat* source cooled the fluid.
  A fluid at rest without a source was unaffected

#### Contaminant dispersion

- **RSolverFluidParticle** diverged at the edge where a pressure outlet with
  backflow meets a no-slip wall (concentration about `3e5` after 20 s on the
  channel model, from about 12 s once the pulse reached the outlet). The
  backflow term was lumped with each node's own `max(-v.n,0)`, which is zero
  at a no-slip node, while the advection boundary term
  `-0.5 * int( v.n * C^2 )` uses the interpolated velocity and fed those nodes
  from the backflow of their neighbours. The term is now lumped by rows of the
  consistent surface matrix, `r_n = int( N_n * sum( N_o * max(-v_o.n,0) ) )`,
  which dominates the energy fed in. The concentration on the channel model
  now decays smoothly after the pulse passes
- **RSolverFluidParticle** advection term changed from skew-symmetric form
  `v . grad(C) + 0.5 * div(v) * C` to advective form with a divergence sink
  `v . grad(C) + 0.5 * max(div(v),0) * C`. Where the discrete flow field
  converges (`div(v) < 0`, tens of `1/s` next to walls on a coarse mesh) the
  skew-symmetric term was a source and piled the contaminant up to 9 times
  the inlet value; the sink still cancels the energy created where the flow
  expands, so the earlier non-solenoidal flow stability is kept. Peak on the
  channel model fell from `9.3` to `3.2` (inlet `1`) with a near zero
  diffusion coefficient, and to `1.08` with an effective one of `1e-2 m^2/s`
- Added tests: uniform concentration in converging flow (peak `7.2` before,
  `2.1` now, exact `1`) and clean backflow through a free face whose velocity
  is zero on its edges (peak `166` before, `2.0` now and not growing)
- **RSolverFluidParticle** blew up in transient runs: the concentration grew
  far above the highest inflow value (`3326` against an inflow of `0.62` on
  the tutorial channel model), first in recirculation zones. Causes, all fixed:
  - a term `Tsupg * v.grad(N_m)` was added to every column of the matrix. It
    is the SUPG weight of the source term, which belongs on the right-hand
    side multiplied by the *Particle rate*; in the matrix it had the wrong
    units, scaled with the time-step size and acted as a source in some rows
    and a sink in others. The SUPG-weighted source is now on the right-hand
    side
  - the SUPG-weighted mass matrix `Tsupg * v.grad(N_m) * N_n` was declared but
    never computed, so the transient SUPG formulation was inconsistent
  - negative concentrations were clipped to zero after each solve. Every
    clipped undershoot added contaminant that was then carried into the next
    time step; the solution is no longer clipped
- Diffusion was assembled as `-k*grad(N).grad(N)`, the same sign error as in
  the fluid heat solver. Diffusion is still zero, so results were not affected
- Wedge and hexahedral elements, which are integrated over several points
  (linear tetrahedra are not), multiplied the matrix accumulated over previous integration
  points by the weight of the current one, and a steady-state solve kept only
  the source of the last integration point. Contributions are now weighted
  and summed per integration point

#### Electrostatics

- **RSolverElectrostatics** recovered the field gradient in `process()` weighted
  by the element Jacobian determinant (and, on surfaces, the thickness), so
  electric field, current density, electric energy and Joule heat scaled with
  element size and did not converge under refinement. The nodal potential and
  the resistivity `|E|/|J|` were unaffected. Thickness and cross area remain in
  the stiffness, and the `getThickness() > 0` / `getCrossArea() > 0` guards
  still skip non-conducting entities
- **Charge density** is assembled with a positive sign on every element type
  (from `div(e0*er*grad(V)) = -rho`); line, surface and volume loops subtracted
  it, so a positive charge lowered the potential and point and volume charges
  acted oppositely. Models driven only by prescribed potentials were unaffected
- Joule heat is stored as the dissipation density `sigma*|E|^2` in `W/m^3`, as
  **RSolverHeat** and **RSolverFluidHeat** expect; it carried an extra
  characteristic element length, making the power of a resistive heater mesh
  dependent. The length computation is removed, and the (unused) **RScales**
  dimension changed from `kg*m^2/s^3` to `kg/(m*s^3)`

#### Heat

- **RSolverHeat** and **RSolverFluidHeat**: the *Heat* boundary condition,
  labelled `[W]`, acted as `W/m^3`, `W/m^2` or `W/m` on volumes, surfaces and
  lines, and was scaled as a total power, so the delivered power depended on
  model size (`1000 W` on a `0.01 m^2` face delivered `40 W`). The total is now
  spread over the entity and the energy balance closes
- **RSolverHeat::getForcedConvection()** demanded a *Fluid temperature*
  component the condition was created without, so any model using *Forced
  convection* stopped with an error. The component now exists and is the
  fall-back where no fluid heat result covers the wall

#### Stress and modal analysis

- **RSolverGeneric::findComputableElements()** required every material
  property registered for the problem type, optional ones included. An element
  without an optional property was left unsolved unless a boundary condition
  on its group made it computable. It now requires only
  **RMaterialProperty::getRequiredTypes()**. This also affected acoustics,
  where the optional *Acoustic damping factor* and the alternative *Speed of
  sound* / *Modulus of elasticity* were all required
- **RSolverStress** surface elements:
  - the element to global rotation used the 3n x 2n matrix of
    **RElement::findJacobian()**, which holds the element frame in every node
    block, so `Rt*K*Rt^T` added up the couplings of all node pairs and the
    surface stiffness and mass were rank deficient. The block diagonal part is
    now used
  - the stiffness was overwritten at each integration point instead of
    accumulated, so only the last point counted. The local mass was accumulated
    across points and added again at each one. Both are now summed once per
    point, which matters for quadrilaterals
  - the stiffness did not carry the surface thickness, unlike the mass, the self
    weight and the thermal load
  - the same stiffness, used for the nodal forces in **process()**, had the
    same defects
- **RSolverStress::store()** set the *Force* display range on the
  *Displacement* variable
- **RSolverStress** thermal stress:
  - the thermal stress of volume and surface elements was subtracted as
    `sum_m B_m^T * D * alpha*dT`, which vanishes because the shape function
    derivatives sum to zero, so the reported stress was `D*B*u` alone - a
    freely expanding body showed `E*alpha*dT` of stress, a clamped one none. It
    is now `D*(B*u - eps_th)`; surfaces had the thermal stress multiplied by
    the thickness as well
  - the surface thermal load used a thermal shear strain and the plain
    `alpha*dT`. In plane strain the thermal strain is `(1+v)*alpha*dT` in both
    in-plane directions and no shear
  - nodal forces of volumes, surfaces and lines were `K*u`; they are now the
    internal elastic force `K*u - f_th`, so the reaction of a thermally loaded
    body balances and a free one shows none
- **tst_solver_stress** checks a heated bar free to expand (`alpha*dT*L`, no
  axial stress, `-E*alpha*dT` laterally, no reaction), a heated clamped bar
  (`-E*alpha*dT` in every direction, reaction `E*alpha*dT*A`), a heated plane
  strain strip (`(1+v)/(1-v)*alpha*dT*L`) and a heated truss
- **tst_solver_stress** checks a strip of quadrilaterals against `F*L/(E*t*w)`
  and its axial modes against `c/(4*L)`
- **RSolverStress**:
  - von Mises was `QN + QS` instead of `sqrt(QN^2 + QS^2)` (up to about 41 %
    too high); the 2D shear invariant of surface elements kept the shear sign
  - modal frequencies are stored in Hz (`sqrt(lambda)/(2*pi)`) as the 3D view
    and report label them, instead of the raw eigenvalue; an unresolved mode is
    reported as zero with a warning
  - line element axial stress was `E*A*eps` (a force) instead of
    `E*(eps - alpha*dT)`, with an extra cross area factor on the thermal part
  - nodal forces were `M*a + K*u` with an acceleration nothing ever wrote; the
    dead term and plumbing are removed and the force is `K*u`
  - `generateNodeBook()`: *Displacement* constrained all three degrees of
    freedom regardless of which components were on
  - `prepare()`: line element stiffness was overwritten at each integration
    point and never multiplied by the Jacobian determinant and weight, making
    trusses too stiff (by the element count on a uniform bar); its thermal
    force had an extra cross area factor and indexed the strain-displacement
    vector by node instead of degree of freedom
  - `prepare()`: *Force* and *Weight* on a point entity were applied in full at
    every point element; they are now spread over its points
  - `assemblyMatrix()`: the modal mass matrix was assembled before local
    rotations and the stiffness after; the rotated mass is now used
  - `applyLocalRotations()`: the load vector at a local-frame node was rotated
    with the transpose of the matrix rotation, so loaded rollers (self weight,
    traction, thermal load) were wrong whenever the local direction was not
    along a global axis
- **RSolverGeneric::updateLocalRotations()**: an entered *Normal* or *Roller
  displacement* direction was honoured only on points; surfaces and lines used
  their geometry. It now applies to them when the condition asks for it, and a
  zero length direction is an error
- **REigenValueSolver**: eigenvalues were wrong - the old Arnoldi/QR iteration
  was off by tens of percent and non-deterministic on a two-degree-of-freedom
  system, and the dominant mode method's shift started at `1e9 * rand()`,
  driving it to the highest modes. With the new methods bar axial modes are
  within 0.5 % of `(2n+1)*c/(4*L)`. `solve()` inverted and sorted the values
  only when more than one was extracted (a single value came back reciprocal);
  methods now return `lambda` and `solve()` only sorts

#### Acoustics

- **RSolverAcoustic**:
  - the mass matrix had a negative sign, making `K - a0*M` indefinite and
    unsolvable by conjugate gradients
  - Newmark velocity and acceleration were never stored, resetting the time
    integration state every step; both are now results
  - the Newmark predictor used current step boundary values instead of the
    start-of-step state
  - acoustic pressure is `p = rho * dphi/dt`, not `rho * phi`
  - the absorbing boundary normal search indexed edge elements by global element
    index, reading out of bounds
  - the particle velocity gradient was scaled by the Jacobian determinant and,
    for volumes, used only the last integration point
  - prescribed velocity picked up velocity components of unrelated conditions
    such as forced convection
  - a zero time-march coefficient divided by zero; it is clamped to the
    average acceleration scheme
  - a transient analysis without an enabled time solver silently became a
    Laplace problem; it is now an error
  - the frequency domain GMRES restart (default 10, which stagnated) is widened
    to fit the system within a fixed memory budget
- **RScales**: velocity potential and its time derivatives were not scaled with
  the mesh, and acoustic particle velocity was scaled by `m*s` instead of `m/s`

---

## Version 1.1.0

### Improvements

- Class **RFileManager** changed to namespace **RFileUtils**
- **RSolverAcoustic, RSolverElectrostatics, RSolverHeat, RSolverMagnetostatics,
  RSolverStress:** element assembly no longer runs inside an `omp critical`
  section. Each thread assembles into its own `RSparseMatrix`/`RRVector`
  (plus `M` for modal stress), and the buffers are merged into the global
  system in a single parallel row-wise pass after the element loop. The
  protected `assemblyMatrix()` methods now take the target matrix/vector as
  parameters instead of writing to the solver members directly.
- **RSolverFluid:** per-thread assembly buffers moved into members
  (`threadAssemblyMatrices`, `threadAssemblyVectors`); the sparse pattern is
  copied into them only when the pattern, mesh, or thread count changes, and
  values are zeroed in place between iterations.
- **RSolverAcoustic, RSolverElectrostatics, RSolverFluidHeat,
  RSolverFluidParticle, RSolverHeat, RSolverMagnetostatics, RSolverStress:**
  `bool` abort flags with `#pragma omp flush` replaced by `std::atomic<bool>`
  with `memory_order_relaxed`, removing explicit memory barriers from the
  element loops.
- **RSolverRadiativeHeat::prepare():** matrix rows are pre-allocated with
  `setNRows()`, so each outer iteration touches only its own row and the
  `omp critical` section around `A.addValue()` is gone.
- **RSolverStress::process():** per-element stress results are written outside
  the `omp critical` section that accumulates node forces.
- **RScales::convert():** the condition-component list is gathered once before
  the parallel region instead of being rebuilt by every thread inside an
  `omp critical` section.
- **RSolverMesh::prepare():** maximum element volume uses an OpenMP
  `reduction(max:)` clause instead of an `omp critical` section.
- **RHemiCube::calculateViewFactors():** the eye-patch loop uses
  `schedule(dynamic)`; emitter patches do far more work than non-emitters, so a
  static split left threads idle.
- **RMatrixSolver:** the sparse CSR cache is now guarded by a mutex and bounded
  to 16 entries (entries are keyed by matrix address, so stale ones would
  otherwise accumulate). `solveCG()`/`solveGMRES()` reuse the cache without
  re-validating it, as `solve()` refreshes it immediately beforehand.
- **RMatrixSolver::solveCG(), solveGMRES():** iterations now also stop when the
  solution diverges, not only when it converges.
- **RIterationInfo:** new `hasDiverged()` method reporting a non-finite error or
  trend.
- **RSolverAcoustic, RSolverElectrostatics, RSolverFluid, RSolverFluidHeat,
  RSolverFluidParticle, RSolverHeat, RSolverMagnetostatics,
  RSolverRadiativeHeat:** `catch (RError error) { ...; throw error; }` replaced
  with `catch (const RError &) { ...; throw; }`, avoiding an exception copy and
  preserving the original exception.
- **RSolverFluid::statistics():** removed temporary `VALIDATION` norm logging.

### Bug fixes

- **RIterationInfo::hasConverged():** a non-finite (NaN/infinite) error or trend
  was reported as *converged*, silently accepting a diverged solve. Non-finite
  values now report divergence via `hasDiverged()`.
- **RConvection::calculateNu():** the Churchill & Chu laminar branch for vertical
  planes and cylinders tested `Ra <= 1.0e-9` instead of `Ra <= 1.0e9`, so
  practically every case took the turbulent correlation.
- **RConvection::calculateNu():** the horizontal-plates case dropped the
  unreachable `0.27 * Ra^(1/4)` branch; that correlation needs plate-orientation
  information which is not available here.
- **REigenValueSolver::solve():** eigenvectors were reordered by pairwise swaps
  (preceded by a spurious `d[0]`/`d[1]` swap), which did not reproduce the sort
  permutation. Rows are now permuted through `indexes` into a copy, guarded by a
  dimension check.
- **REigenValueSolver::solveRayleigh():** the shifted system was solved with `M`
  instead of the shifted matrix `M2`.
- **REigenValueSolver::qlDecomposition():** convergence test `m >= l` relaxed the
  exit condition and could terminate the sweep early; corrected to `m == l`.
- **REigenValueSolver::qrDecomposition():** `RLogger::unindent()` was skipped on
  the converged path, leaving log indentation unbalanced.
- **RHemiCube::_init():** existing sectors were leaked when copying into an
  already-populated hemicube; they are now deleted first. `operator=()` also
  guards against self-assignment.
- **RSolverHeat::prepare():** the `B` matrix was not zeroed between line elements,
  so contributions accumulated across elements.
- **RSolverHeat::prepare():** `htc`/`htt` were shared across the parallel surface
  loop while `getNaturalConvection()` overwrites them per element — a data race.
  Each iteration now takes its own copy of the surface values.
- **RSolverGeneric::writeResults():** the time-step modulo was evaluated without
  checking the output frequency, dividing by zero when it is 0.
- **RSolverRadiativeHeat::process():** element/patch area ratio was computed
  without checking for a zero patch area.
- **RMatrixSolver::solveCG():** `ro1 = std::max(ro1,eps)` flipped the sign of a
  negative `ro1`; the magnitude is now clamped while the sign is preserved.
- **RSolverFluid::clearShapeDerivatives():** the pointer vector was not cleared
  after deleting its contents, leaving dangling pointers. `prepare()` now clears
  the cached derivatives before recomputing them when the mesh changed.

---

## Version 1.0.1

### Improvements

- Added unit tests based on QTest framework

---

## Version 1.0.0

### Improvements

- **RSolverFluid::prepare():** `Ae`/`be` element matrices lifted into `FluidMatrixContainer`
  as thread-local storage, eliminating a heap allocation and deallocation for every
  element on every assembly pass.
- **RSolverFluid::prepare():** four sequential `convertNodeToElementVector` calls
  replaced with a single OpenMP parallel loop, reducing four element traversals
  to one.
- **RSolverFluid::prepare():** `bool` abort flag with `#pragma omp flush` replaced by
  `std::atomic<bool>` with `memory_order_relaxed`, removing explicit memory barriers
  from the check at the top of every element iteration.
- **RSolverFluid::prepare():** `std::pow(x, 2)` in surface-element gravity-magnitude
  calculation replaced with direct multiplication.
- **RSolverGeneric::findInwardElements():** O(`N_surfaces` × `N_elements`) nested scan
  replaced with a pre-built node-to-volume-element index constructed in one
  O(`N_elements`) pass, reducing the per-surface-element search from O(`N_elements`)
  to O(`local_node_degree`).
- **RSolverGeneric::processMonitoringPoints():** missing `break` added after the
  containing element is found, stopping the O(`N_elements`) `isInside()` scan as
  soon as the result is known.
- **RHemiCubeSector:** `limitBox` (bounding box of the limit polygon) is now cached at
  construction time instead of being recomputed on every `testVisibility()` call.
- **RHemiCube::calculateViewFactors():** element triangulations are pre-computed once
  before the parallel eye-patch loop instead of being recomputed for every
  (eye-patch, element) pair.
- **RHemiCubeTriangleComp:** sort comparator now uses squared distances, eliminating
  all `sqrt` calls from the O(N log N) triangle sort.
- **RSolverRadiativeHeat::prepare():** per-thread `b[i]` is now accumulated in a local
  variable and the `omp critical` section covers only `A.addValue`, removing the
  serialisation of the entire inner j-loop.
- **RSolverHeat::prepare():** `getTimeSolver().getEnabled()` hoisted out of the
  innermost integration-point loop into a single `const bool`.
- **RSolverStress::prepare(), process():** the compound condition
  `getEnabled() || problemType==MODAL` hoisted out of all inner loops.
- **RConvection::calculateGr():** `pow(x, 2.0)` and `pow(x, 3.0)` replaced with direct
  multiplication.
- **RSolverGeneric:** node-book generation now batches disabled positions and
  rebuilds the compacted book in one linear pass, avoiding repeated full-book
  consolidation while applying boundary-condition constraints.
- **RSolverFluid:** node-book generation uses the batched `RSolverGeneric` path, and
  average stream-velocity calculation now uses direct multiplication plus an
  OpenMP reduction instead of `pow()` and atomic accumulation.
- **RSolverFluidHeat and RSolverFluidParticle:** matrix assembly now uses per-thread
  sparse matrices/vectors and merges after the parallel element loop, removing
  the OpenMP critical section around element assembly.
- **RSolverFluidHeat and RSolverFluidParticle:** shape derivatives, node books, and
  stream velocity are reused across iterations unless the mesh or first-iteration
  state requires recomputation.
- **RSolverFluidHeat and RSolverFluidParticle:** per-element velocity-divergence
  temporaries are reused from matrix containers instead of being allocated in
  every element integration path.
- **RSolverFluid::computeElementConstantDerivative():** intermediate element-level
  matrices/vectors are no longer materialized and cleared for every element.
  The final `Ae`/`be` contributions are accumulated directly, reducing memory
  traffic in the constant-derivative fluid assembly path.
- **RSolverFluid::prepare():** the global sparse matrix pattern is now built once
  when the mesh/node book changes and numeric values are zeroed in-place between
  iterations, avoiding repeated sparse insertions for stable systems.
- **RSolverFluid::prepare():** each assembled element now caches its active local
  DOFs and global sparse row/column positions; threaded assembly iterates only
  active entries and writes directly to cached sparse positions.
- **RMatrixSolver:** CG and GMRES cache sparse row indexes and values once per solve,
  avoiding repeated sparse-matrix lookups in matrix-vector products.
- **RMatrixSolver:** CG updates/residual norms and GMRES Arnoldi orthogonalization
  work are now parallelized more broadly, and hot-loop `pow(x, 2)` calls were
  replaced with direct multiplication.
- **RMatrixSolver:** sparse matrix data is now cached in a flat CSR-style layout and
  reused across solver instances for the same `RSparseMatrix` when the row pattern
  is unchanged; CG/GMRES SpMV and matrix norm evaluation use this cache.
- **RMatrixSolver::solveGMRES():** Arnoldi orthogonalization batches all current
  Krylov dot products and applies the correction in a single vector pass,
  reducing synchronization inside the inner iteration.
- **RMatrixPreconditioner:** Jacobi stores inverse diagonal values and applies them
  in parallel; block Jacobi now precomputes inverse blocks once and applies them
  as dense block-vector products instead of solving each block every iteration.
- Public solver headers and implementations now use empty parameter lists `()`
  instead of `(void)` for no-argument functions.

### Bug fixes

- **RConvection::getFluidTemp():** was returning surface temperature (Ts) instead of
  fluid temperature (Tf).
- **RConvection::calculateNu():** laminar internal forced convection Nusselt number
  was dividing by `(Re*Pr)^(2/3)` instead of multiplying by `(Re*Pr)^(1/3)`.
- **RConvection::calculateNu():** unreachable branch in the horizontal-plates case
  corrected; Ra ranges now cover all cases without overlap or gap.
- **RHemiCubeSector::rayTraceTriangle():** depth-skip guard was testing pixel row `i`
  instead of the current pixel (`pixelId`), causing incorrect occlusion decisions.
- **REigenValueSolver::qlDecomposition():** inner Givens rotation loop incremented `i`
  instead of decrementing it, producing an infinite loop or out-of-bounds access.
  Loop variable changed to `signed int` to handle the `l=0` boundary safely.
- **REigenValueSolver::solveRayleigh():** initial shift `mu` was computed from an
  uninitialised vector element; replaced with a bounded random value.
- **R_EIS_PYTHAG macro:** arguments were not parenthesised, causing wrong results
  when expressions with lower precedence than `*` were passed.
- **RSolverRadiativeHeat::prepare():** RHS vector was assembled into `b[j]` (receiving
  patch) instead of `b[i]` (emitting patch), producing a wrong system. The write to
  `b[i]` for the ambient term was also outside the critical section, causing a data
  race under OpenMP.
- **RSolverGeneric::run():** `static local updateScalesDone` persisted for the process
  lifetime, preventing `updateScales()` from being called on subsequent solves.
  Replaced with the existing `firstRun` member.
- **RSolverWave::prepare():** `static local firstTime` was never reset, so initial
  conditions were skipped on every run after the first. Replaced with `firstRun`.
- **RSolverFluid, RSolverFluidHeat, RSolverFluidParticle:** static locals `counter` and
  `oldResidual` in `statistics()` were never reset between solver runs, corrupting
  convergence history output. Promoted to member variables.
- **RSolverFluidHeat:** element heat accumulation now sizes node accumulation arrays
  by node count instead of element count.
- **RSolverFluidParticle:** particle-rate recovery now uses element count for
  element-applied values instead of node count.
