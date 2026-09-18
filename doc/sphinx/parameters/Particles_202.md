(parameters:Particles_202)=
# Particles 2


## **Subsection:** Particles 2


::::{dropdown} __Parameter:__ {ref}`Addition histogram granularity<parameters:Particles_202/Addition_20histogram_20granularity>`
:name: parameters:Particles_202/Addition_20histogram_20granularity
**Default value:** 3

**Pattern:** [Integer range 2...2147483647 (inclusive)]

**Documentation:** The number of subdivisions of each cell in each spatial dimension when adding particles using histogram based methods. Lower granularities are generally better for histogram methods.
::::

::::{dropdown} __Parameter:__ {ref}`Addition point density function granularity<parameters:Particles_202/Addition_20point_20density_20function_20granularity>`
:name: parameters:Particles_202/Addition_20point_20density_20function_20granularity
**Default value:** 6

**Pattern:** [Integer range 2...2147483647 (inclusive)]

**Documentation:** The number of subdivisions of each cell in each spatial dimension when adding particles using point density function based methods. Higher granularities are generally better for point density function based methods but might be slower.
::::

::::{dropdown} __Parameter:__ {ref}`Allow cells without particles<parameters:Particles_202/Allow_20cells_20without_20particles>`
:name: parameters:Particles_202/Allow_20cells_20without_20particles
**Default value:** false

**Pattern:** [Bool]

**Documentation:** By default, every cell needs to contain particles to use this interpolator plugin. If this parameter is set to true, cells are allowed to have no particles. In case both the current cell and its neighbors are empty, the interpolator will return 0 for the current cell&rsquo;s properties.
::::

::::{dropdown} __Parameter:__ {ref}`Bandwidth<parameters:Particles_202/Bandwidth>`
:name: parameters:Particles_202/Bandwidth
**Default value:** 0.3

**Pattern:** [Double 0.3...MAX_DOUBLE (inclusive)]

**Documentation:** The bandwidth value is used to scale the kernel function when generating the point density function of particles. The bandwidth is measured as a fraction of the cells extent in one spatial dimension. For example, the default bandwidth of 0.3 represents a size equal to 30 percent of the cells size in one spatial dimension.
::::

::::{dropdown} __Parameter:__ {ref}`Integration scheme<parameters:Particles_202/Integration_20scheme>`
:name: parameters:Particles_202/Integration_20scheme
**Default value:** rk2

**Pattern:** [Selection euler|rk2|rk4 ]

**Documentation:** This parameter is used to decide which method to use to solve the equation that describes the position of particles, i.e., $\frac{d}{dt}\mathbf x_k(t) = \mathbf u(\mathbf x_k(t),t)$, where $k$ is an index that runs over all particles, and $\mathbf u(\mathbf x,t)$ is the velocity field that results from the Stokes equations.

In practice, the exact velocity $\mathbf u(\mathbf x,t)$ is of course not available, but only a numerical approximation $\mathbf u_h(\mathbf x,t)$. Furthermore, this approximation is only available at discrete time steps, $\mathbf u^n(\mathbf x)=\mathbf u(\mathbf x,t^n)$, and these need to be interpolated between time steps if the integrator for the equation above requires an evaluation at time points between the discrete time steps. If we denote this interpolation in time by $\tilde{\mathbf u}_h(\mathbf x,t)$ where $\tilde{\mathbf u}_h(\mathbf x,t^n)=\mathbf u^n(\mathbf x)$, then the equation the differential equation solver really tries to solve is $\frac{d}{dt}\tilde{\mathbf x}_k(t) =  \tilde{\mathbf u}_h(\mathbf x_k(t),t)$.

As a consequence of these considerations, if you try to assess convergence properties of an ODE integrator -- for example to verify that the RK4 integrator converges with fourth order --, it is important to recall that the integrator may not solve the equation you think it solves. If, for example, we call the numerical solution of the ODE $\tilde{\mathbf x}_{k,h}(t)$, then the error will typically satisfy a relationship like $\left\| \tilde{\mathbf{x}}_k(T) - \tilde{\mathbf{x}}_{k,h}(T) \right\| \le C(T) \Delta t^p$, where $\Delta t$ is the time step and $p$ the convergence order of the method, and $C(T)$ is a (generally unknown) constant that depends on the end time $T$ at which one compares the solutions. On the other hand, an analytically computed trajectory would likely use the *exact* velocity, and one may be tempted to compute $\| \mathbf x_k(T) - \tilde{\mathbf x}_{k,h}(T) \|$, but this quantity will, in the best case, only satisfy an estimate of the form $\left\| \mathbf x_k(T) - \tilde{\mathbf x}_{k,h}(T) \right\| \le C_1(T) \Delta t^p + C_2(T) \| \mathbf u-\mathbf u_h \| + C_3(T) \| \mathbf u_h-\tilde{\mathbf u}_h \|$ with appropriately chosen norms for the second and third term. These second and third terms typically converge to zero at relatively low rates (compared to the order $p$ of the integrator, which can often be chosen relatively high) in the mesh size $h$ and the time step size $\Delta t$, limiting the overall accuracy of the ODE integrator.

Select one of the following models:

&lsquo;euler&rsquo;: Explicit Euler scheme integrator, where $y_{n+1} = y_n + \Delta t \, v(y_n)$. This requires only one integration substep per timestep.

&lsquo;rk2&rsquo;: Second Order Runge Kutta integrator $y_{n+1} = y_n + \Delta t\, v(t_{n+1/2}, y_{n} + \frac{1}{2} k_1)$ where $k_1 = \Delta t\, v(t_{n}, y_{n})$

&lsquo;rk4&rsquo;: Runge Kutta fourth order integrator, where $y_{n+1} = y_n + \frac{1}{6} k_1 + \frac{1}{3} k_2 + \frac{1}{3} k_3 + \frac{1}{6} k_4$ and $k_1$, $k_2$, $k_3$, $k_4$ are defined as usual.
::::

::::{dropdown} __Parameter:__ {ref}`Interpolation scheme<parameters:Particles_202/Interpolation_20scheme>`
:name: parameters:Particles_202/Interpolation_20scheme
**Default value:** cell average

**Pattern:** [Selection cell average|distance weighted average|harmonic average|linear least squares|nearest neighbor|quadratic least squares|quaternion average|bilinear least squares ]

**Documentation:** Select one of the following models:

&lsquo;cell average&rsquo;: Return the arithmetic average of all particle properties in the given cell, or in the neighboring cells if the given cell is empty. In case the neighboring cells are also empty, and &rsquo;Allow cells without particles&rsquo; is set to true, the interpolator returns 0. Otherwise, an exception is thrown.

&lsquo;distance weighted average&rsquo;: Interpolates particle properties onto a vector of points using a distance weighed averaging method.

&lsquo;harmonic average&rsquo;: Return the harmonic average of all particle properties in the given cell. If the cell contains no particles, return the harmonic average of the properties in the neighboring cells. In case the neighboring cells are also empty, and &rsquo;Allow cells without particles&rsquo; is set to true, the interpolator returns 0. Otherwise, an exception is thrown.

&lsquo;linear least squares&rsquo;: Uses linear least squares to obtain the slopes and center of a 2d or 3d plane from the particle positions and a particular property value on those particles. Interpolate this property onto a vector of points. If the limiter is enabled then it will ensure the interpolated properties do not exceed the range of the minimum and maximum of the values of the property on the particles. Note that deal.II must be configured with BLAS and LAPACK to support this operation.

&lsquo;nearest neighbor&rsquo;: Return the properties of the nearest neighboring particle in the current cell, or nearest particle in nearest neighboring cell if current cell is empty. In case the neighboring cells are also empty, and &rsquo;Allow cells without particles&rsquo; is set to true, the interpolator returns 0. Otherwise, an exception is thrown.

&lsquo;quadratic least squares&rsquo;: Interpolates particle properties onto a vector of points using a quadratic least squares method. Note that deal.II must be configured with BLAS/LAPACK.

&lsquo;quaternion average&rsquo;: Return an average rotation represented by quaternions, with the option to take into account a crystal symmetry group.All other properties are averaged with a base interpolation scheme.

&lsquo;bilinear least squares&rsquo;: Deprecated, now an alias for &lsquo;linear least squares&rsquo;. This alias will be removed in the future.
::::

::::{dropdown} __Parameter:__ {ref}`List of particle properties<parameters:Particles_202/List_20of_20particle_20properties>`
:name: parameters:Particles_202/List_20of_20particle_20properties
**Default value:**

**Pattern:** [MultipleSelection composition|composition reaction|cpo bingham average|cpo elastic tensor|crust and lithosphere formation|crystal preferred orientation|elastic stress|elastic tensor decomposition|function|general composition reaction|grain size|initial composition|initial position|integrated strain|integrated strain invariant|melt particle|pT path|particle generation time|position|reference position|strain rate|velocity|velocity gradient|viscoplastic strain invariants ]

**Documentation:** A comma separated list of particle properties that should be tracked. By default none is selected, which means only position, velocity and id of the particles are output.

The following properties are available:

&lsquo;composition&rsquo;: Implementation of a plugin in which the particle property is defined by the compositional fields in the model. This can be used to track solid composition evolution over time.

&lsquo;composition reaction&rsquo;: Implementation of a plugin in which the particle property is given as the initial composition at the particle&rsquo;s initial position, and is updated during the simulation time according to reactions that are specified as functions in the input file. Each reaction has exactly one reactant and one product. Each particle gets as many properties as there are compositional fields. The reactions are described by two functions, and the change in each composition at the time a reaction occurs is computed as the product of the two functions. The &rsquo;Reaction area function&rsquo; describes the area where the reaction takes place. It can be spatially variable, but does not depend on time. The &rsquo;Reaction rate function&rsquo; describes how the change in composition depends on these compositions themselves and on time. To use this particle property for a given compositional field, set the &rsquo;Mapped particle properties&rsquo; to &rsquo;name_of_field:name_of_field reaction&rsquo;, i.e., the name of the particle property for each field is the name of the compositional field with the word &rsquo;reaction&rsquo; added at the end.

&lsquo;cpo bingham average&rsquo;: This is a particle property plugin which computes the Bingham average for the Crystal Preferred Orientation particle property plugin so that it can be visualized.

&lsquo;cpo elastic tensor&rsquo;: A plugin in which the particle property tensor is defined as the Voigt average of the elastic tensors of the minerals in the textured rock.Currently only Olivine and Enstatite are supported.

&lsquo;crust and lithosphere formation&rsquo;: A plugin in which the particle property is defined as the evolving chemical composition that results from the formation of oceanic crust and lithosphere as mantle material approaches the surface and melts. Note that this does not necessarily conserves the bulk chemical composition of the mantle, since the conversion only depends on the mantle flow. See the crust and lithosphere formation reaction model documentation for more detailed information.

&lsquo;crystal preferred orientation&rsquo;: WARNING: all the CPO plugins are a work in progress and not ready for production use yet. See https://github.com/geodynamics/aspect/issues/3885 for current status and alternatives. The plugin manages and computes the evolution of Lattice/Crystal Preferred Orientations (LPO/CPO) on particles. Each ASPECT particle can be assigned many grains. Each grain is assigned a size and a orientation matrix. This allows for CPO evolution tracking with polycrystalline kinematic CrystalPreferredOrientation evolution models such as D-Rex (Kaminski and Ribe, 2001; Kaminski et al., 2004).

&lsquo;elastic stress&rsquo;: A plugin in which the particle property tensor is defined as the total elastic stress a particle has accumulated. This plugin modifies the properties with the name ve_stress_*. It first applies the stress change resulting from system evolution during the previous computational timestep, and then the rotation of those stresses into the current timestep. See the viscoelastic or visco_plastic material model documentation for more detailed information.

&lsquo;elastic tensor decomposition&rsquo;: A plugin which decomposes the elastic tensor into different approximations (Isotropic, Hexagonal, Tetragonal, Orthorhombic, Monoclinic and Triclinic) and provides the eigenvectors of the tensor.

&lsquo;function&rsquo;: Implementation of a model in which the particle property is set by evaluating an explicit function at the initial position of each particle. The function is defined in the parameters in section &ldquo;Particles|Function&rdquo;. The format of these functions follows the syntax understood by the muparser library, see {ref}`sec:run-aspect:parameters-overview:muparser-format`.

&lsquo;general composition reaction&rsquo;: A particle property that stores compositional fields and updates them using the &rsquo;reaction terms&rsquo; returned by the material model. While this particle property allows fields to be tracked on different particle managers, for now it is recommended to have only one particle manager with this property in your simulation.

&lsquo;grain size&rsquo;: A plugin in which the particle property is defined as the evolving grain size of a particle. See the grain_size material model documentation for more detailed information.

&lsquo;initial composition&rsquo;: Implementation of a plugin in which the particle property is given as the initial composition at the particle&rsquo;s initial position. The &rsquo;Selected compositional fields&rsquo; chooses which compositional fields to track on this particle manager. If no &rsquo;Selected compositional fields&rsquo; are chosen, the particle manager gets as many properties as there are compositional fields.

&lsquo;initial position&rsquo;: Implementation of a plugin in which the particle property is given as the initial position of the particle. This property is vector-valued with as many components as there are space dimensions. In practice, it is often most useful to only visualize one of the components of this vector, or the magnitude of the vector. For example, in a spherical mantle simulation, the magnitude of this property equals the starting radius of a particle, and is thereby indicative of which part of the mantle a particle comes from.

&lsquo;integrated strain&rsquo;: A plugin in which the particle property tensor is defined as the deformation gradient tensor $\mathbf F$ this particle has experienced. $\mathbf F$ can be polar-decomposed into the left stretching tensor $\mathbf L$ (the finite strain we are interested in), and the rotation tensor $\mathbf Q$. See the corresponding cookbook in the manual for more detailed information.

&lsquo;integrated strain invariant&rsquo;: A plugin in which the particle property is defined as the finite strain invariant ($\varepsilon_{ii}$). This property is calculated with the timestep ($dt$) and the second invariant of the deviatoric strain rate tensor ($\dot{\varepsilon}_{ii}$), where the value at time step $n$ is $\varepsilon_{ii}^{n} = \varepsilon_{ii}^{n-1} + dt\dot{\varepsilon}_{ii}$.

&lsquo;melt particle&rsquo;: Implementation of a plugin in which the particle property is defined as presence of melt above a threshold, which can be set as an input parameter. This property is set to 0 if melt is not present and set to 1 if melt is present.

&lsquo;pT path&rsquo;: Implementation of a plugin in which the particle property is defined as the current pressure and temperature at this position. This can be used to generate pressure-temperature paths of material points over time.

&lsquo;particle generation time&rsquo;: A plugin that stores the model time at which the particle was generated in the model domain.

&lsquo;position&rsquo;: Implementation of a plugin in which the particle property is defined as the current position.

&lsquo;reference position&rsquo;: Implementation of a plugin in which the particle property is defined as the current reference position.

&lsquo;strain rate&rsquo;: Implementation of a plugin in which the time evolution of strain rate is saved and stored on the particles.

&lsquo;velocity&rsquo;: Implementation of a plugin in which the particle property is defined as the recent velocity at this position. The velocity depends on whether the particle manager is being advected with a solid or fluid velocity.

&lsquo;velocity gradient&rsquo;: Implementation of a plugin in which the particle property is defined as the recent velocity gradient at this position.

&lsquo;viscoplastic strain invariants&rsquo;: A plugin that calculates the finite strain invariant a particle has experienced and assigns it to either the plastic and/or viscous strain field based on whether the material is plastically yielding, or the total strain field used in the visco plastic material model. The implementation of this property is equivalent to the implementation for compositional fields that is located in the plugin in `benchmarks/buiter\_et\_al\_2008\_jgr/plugin/`,and is effectively the same as what the visco plastic material model uses for compositional fields.
::::

::::{dropdown} __Parameter:__ {ref}`Load balancing strategy<parameters:Particles_202/Load_20balancing_20strategy>`
:name: parameters:Particles_202/Load_20balancing_20strategy
**Default value:** repartition

**Pattern:** [MultipleSelection none|remove particles|add particles|remove and add particles|repartition ]

**Documentation:** Strategy that is used to balance the computational load across processors for adaptive meshes.
::::

::::{dropdown} __Parameter:__ {ref}`Maximum particles per cell<parameters:Particles_202/Maximum_20particles_20per_20cell>`
:name: parameters:Particles_202/Maximum_20particles_20per_20cell
**Default value:** 100

**Pattern:** [Integer range 0...2147483647 (inclusive)]

**Documentation:** Upper limit for particle number per cell. This limit is useful for adaptive meshes to prevent coarse cells from slowing down the whole model. It will be checked and enforced after mesh refinement, after MPI transfer of particles and after particle movement, but only if the load balancing strategy includes removing particles. If there are `n\_number\_of\_particles` $>$ `max\_particles\_per\_cell` particles in one cell then `n\_number\_of\_particles` - `max\_particles\_per\_cell` particles in this cell are randomly chosen and destroyed.
::::

::::{dropdown} __Parameter:__ {ref}`Minimum particles per cell<parameters:Particles_202/Minimum_20particles_20per_20cell>`
:name: parameters:Particles_202/Minimum_20particles_20per_20cell
**Default value:** 0

**Pattern:** [Integer range 0...2147483647 (inclusive)]

**Documentation:** Lower limit for particle number per cell. This limit is useful for adaptive meshes to prevent fine cells from being empty of particles. It will be checked and enforced after mesh refinement and after particle movement, but only if the load balancing strategy includes adding particles. If there are `n\_number\_of\_particles` $<$ `min\_particles\_per\_cell` particles in one cell then `min\_particles\_per\_cell` - `n\_number\_of\_particles` particles are generated and randomly placed in this cell. If the particles carry properties the individual property plugins control how the properties of the new particles are initialized.
::::

::::{dropdown} __Parameter:__ {ref}`Particle addition algorithm<parameters:Particles_202/Particle_20addition_20algorithm>`
:name: parameters:Particles_202/Particle_20addition_20algorithm
**Default value:** random

**Pattern:** [Selection random|histogram|point density function ]

**Documentation:** Algorithm used to add particles to cells.
::::

::::{dropdown} __Parameter:__ {ref}`Particle advection velocity<parameters:Particles_202/Particle_20advection_20velocity>`
:name: parameters:Particles_202/Particle_20advection_20velocity
**Default value:** automatic

**Pattern:** [Selection automatic|fluid|solid ]

**Documentation:** This parameter determines which velocity will be used to advect a particular particle manager. This can be the solid velocity (if option &rsquo;solid&rsquo; is chosen), or the fluid velocity obtained by solving the coupled Stokes/Darcy equations in simulations with melt transport (if &rsquo;fluid&rsquo; is chosen). If &rsquo;automatic&rsquo; is chosen, particles are advected with the melt velocity in case both melt transport is turned on and the particle property &rsquo;melt particle&rsquo; is used in the simulation.)
::::

::::{dropdown} __Parameter:__ {ref}`Particle generator name<parameters:Particles_202/Particle_20generator_20name>`
:name: parameters:Particles_202/Particle_20generator_20name
**Default value:** random uniform

**Pattern:** [Selection ascii file|probability density function|quadrature points|random uniform|reference cell|uniform box|uniform radial ]

**Documentation:** Select one of the following models:

&lsquo;ascii file&rsquo;: Generates a distribution of particles from coordinates specified in an Ascii data file. The file format is a simple text file, with as many columns as spatial dimensions and as many lines as particles to be generated. Initial comment lines starting with &lsquo;#&rsquo; will be discarded. Note that this plugin always generates as many particles as there are coordinates in the data file, the &ldquo;Particles/Number of particles&rdquo; parameter has no effect on this plugin. All of the values that define this generator are read from a section &ldquo;Particles/Generator/Ascii file&rdquo; in the input file, see {ref}`parameters:Particles/Generator/Ascii_20file`.

&lsquo;probability density function&rsquo;: Generate a random distribution of particles over the entire simulation domain. The probability density is prescribed in the form of a user-prescribed function. The format of this function follows the syntax understood by the muparser library, see {ref}`sec:run-aspect:parameters-overview:muparser-format`. The return value of the function is always checked to be a non-negative probability density but it can be zero in parts of the domain.

&lsquo;quadrature points&rsquo;: Generates particles at the quadrature points of each active cell of the triangulation. Here, Gauss quadrature of degree (velocity\_degree + 1), is used similarly to the assembly of Stokes matrix.

&lsquo;random uniform&rsquo;: Generates a random uniform distribution of particles over the entire simulation domain. This generator can be understood as the special case of the &rsquo;probability density function&rsquo; generator where the probability density is constant over the domain.

&lsquo;reference cell&rsquo;: Generates a uniform distribution of particles per cell and spatial direction in the unit cell and transforms each of the particles back to real region in the model domain. Uniform here means the particles will be generated with an equal spacing in each spatial dimension.

&lsquo;uniform box&rsquo;: Generate a uniform distribution of particles over a rectangular domain in 2d or 3d. Uniform here means the particles will be generated with an equal spacing in each spatial dimension. Note that in order to produce a regular distribution the number of generated particles might not exactly match the one specified in the input file.

&lsquo;uniform radial&rsquo;: Generate a uniform distribution of particles over a spherical domain in 2d or 3d. Uniform here means the particles will be generated with an equal spacing in each spherical spatial dimension, i.e., the particles are created at positions that increase linearly with equal spacing in radius, colatitude and longitude around a certain center point. Note that in order to produce a regular distribution the number of generated particles might not exactly match the one specified in the input file.
::::

::::{dropdown} __Parameter:__ {ref}`Particle population name<parameters:Particles_202/Particle_20population_20name>`
:name: parameters:Particles_202/Particle_20population_20name
**Default value:** constant

**Pattern:** [Selection constant ]

**Documentation:** Select one of the following models:

&lsquo;constant&rsquo;: Prescribes a constant minimum and maximum number of particles allowed in each cell. The corresponding input parameters are read from the general &ldquo;Particles/&rdquo; section in the input file. Minimum and maximum particle counts are only enforced if particles are added or removed as part of the particle load balancing.
::::

::::{dropdown} __Parameter:__ {ref}`Particle removal algorithm<parameters:Particles_202/Particle_20removal_20algorithm>`
:name: parameters:Particles_202/Particle_20removal_20algorithm
**Default value:** random

**Pattern:** [Selection random|point density function ]

**Documentation:** Algorithm used to delete excess particles from cells. If point density function is chosen, the particle manager will generate a point density function from the locations of each particle and remove the particle whose position is at the maximum of the point density function.
::::

::::{dropdown} __Parameter:__ {ref}`Particle weight<parameters:Particles_202/Particle_20weight>`
:name: parameters:Particles_202/Particle_20weight
**Default value:** 10

**Pattern:** [Integer range 0...2147483647 (inclusive)]

**Documentation:** Weight that is associated with the computational load of a single particle. The sum of particle weights will be added to the sum of cell weights to determine the partitioning of the mesh if the &lsquo;repartition&rsquo; particle load balancing strategy is selected. The optimal weight depends on the used integrator and particle properties. In general for a more expensive integrator and more expensive properties a larger particle weight is recommended. Before adding the weights of particles, each cell already carries a weight of 1000 to account for the cost of field-based computations.
::::

::::{dropdown} __Parameter:__ {ref}`Point density kernel function<parameters:Particles_202/Point_20density_20kernel_20function>`
:name: parameters:Particles_202/Point_20density_20kernel_20function
**Default value:** cutoff c1 dealii

**Pattern:** [Selection epanechnikov|cutoff c1 dealii|cutoff w1 dealii|uniform|triangular|gaussian ]

**Documentation:** The kernel function is summed at each particle location to generate a point density function of the particle locations according to a process known as kernel density estimation. Because kernel density estimation sums the value of a kernel function centered on each point of interest to every other point in the dataset, the only parameter of each kernel function is the distance between the particles, and each kernel function only returns a single value depending on this distance. The return value of each function is also scaled by the selected bandwidth value.The gaussian function uses the gaussian distribution to generate an output from the input distance. The output of the triangular function decreases at a constant rate with increasing distance between the particles. The uniform function returns a constant value as long as the distance between particles is less than the selected bandwidth.The cutoff w1 and cutoff c1 dealii options call the deal.II functions called cutoffW1 and cutoffC1 respectively. These are functions whose return values decrease with distance. A more detailed explanation on these two function are available in the deal.II documentation. The epanechnikov function is a parabolic function which also returns a lower value as distance increases. The epanechnikov kernel is theoretically the most efficient possible kernel to use in kernel density estimation.
::::

::::{dropdown} __Parameter:__ {ref}`Update ghost particles<parameters:Particles_202/Update_20ghost_20particles>`
:name: parameters:Particles_202/Update_20ghost_20particles
**Default value:** true

**Pattern:** [Bool]

**Documentation:** Some particle interpolation algorithms require knowledge about particles in neighboring cells. To allow this, particles in ghost cells need to be exchanged between the processes neighboring this cell. This parameter determines whether this transport is happening. This parameter is deprecated and will be removed in the future. Ghost particle updates are always performed. Please set the parameter to &lsquo;true&rsquo;.
::::

(parameters:Particles_202/CPO_20Bingham_20Average)=
## **Subsection:** Particles 2 / CPO Bingham Average
::::{dropdown} __Parameter:__ {ref}`Number of samples<parameters:Particles_202/CPO_20Bingham_20Average/Number_20of_20samples>`
:name: parameters:Particles_202/CPO_20Bingham_20Average/Number_20of_20samples
**Default value:** 0

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** This determines how many samples are taken when using the random draw volume averaging. Setting it to zero means that the number of samples is set to be equal to the number of grains.
::::

::::{dropdown} __Parameter:__ {ref}`Random number seed<parameters:Particles_202/CPO_20Bingham_20Average/Random_20number_20seed>`
:name: parameters:Particles_202/CPO_20Bingham_20Average/Random_20number_20seed
**Default value:** 1

**Pattern:** [Integer range 0...2147483647 (inclusive)]

**Documentation:** The seed used to generate random numbers. This will make sure that results are reproducible as long as the problem is run with the same amount of MPI processes. It is implemented as final seed = Random number seed + MPI Rank.
::::

::::{dropdown} __Parameter:__ {ref}`Rotation format<parameters:Particles_202/CPO_20Bingham_20Average/Rotation_20format>`
:name: parameters:Particles_202/CPO_20Bingham_20Average/Rotation_20format
**Default value:** full matrix

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** Options: full matrix, euler angles, quaternion. This determines whether the orientations will be saved as: full matrix: returns 3 eigenvectors, i.e. one full rotation matrix for each axis; Euler angles: returns one set of 3 Euler angles in the zxz convention (not equivalent to the Bunge convention); they represent a passive rotation matrix derived from the principal eigenvectors of each axis; quaternion: returns a unit quaternion representing an active rotation matrix derived from the principal eigenvectors of each axis.
::::

(parameters:Particles_202/Composition_20reaction)=
## **Subsection:** Particles 2 / Composition reaction
::::{dropdown} __Parameter:__ {ref}`List of products<parameters:Particles_202/Composition_20reaction/List_20of_20products>`
:name: parameters:Particles_202/Composition_20reaction/List_20of_20products
**Default value:**

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** Select the compositional fields that are the reaction outputs. Each entry represents the output of one reaction. The parameter should contain a list of compositional field names, one per reaction. &rsquo;background&rsquo; can be selected to set up a reaction without products. Needs to have as many entries as the &rsquo;List of reactants&rsquo;.
::::

::::{dropdown} __Parameter:__ {ref}`List of reactants<parameters:Particles_202/Composition_20reaction/List_20of_20reactants>`
:name: parameters:Particles_202/Composition_20reaction/List_20of_20reactants
**Default value:**

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** Select the compositional fields that are the reaction inputs. Each entry represents the input for one reaction. The parameter should contain a list of compositional field names, one per reaction. &rsquo;background&rsquo; can be selected to set up a reaction without reactants. The length of this list determines the number of components in the reaction function.
::::

::::{dropdown} __Parameter:__ {ref}`List of reaction times<parameters:Particles_202/Composition_20reaction/List_20of_20reaction_20times>`
:name: parameters:Particles_202/Composition_20reaction/List_20of_20reaction_20times
**Default value:**

**Pattern:** [List of <[Double 0...MAX_DOUBLE (inclusive)]> of length 0...4294967295 (inclusive)]

**Documentation:** List a specific point in time when each reaction should occur during the simulation. If set to zero, the reaction occurs throughout the whole simulation.Units: yr or s, depending on the &ldquo;Use years instead of seconds&rdquo; parameter.
::::

(parameters:Particles_202/Composition_20reaction/Reaction_20area_20function)=
## **Subsection:** Particles 2 / Composition reaction / Reaction area function
::::{dropdown} __Parameter:__ {ref}`Coordinate system<parameters:Particles_202/Composition_20reaction/Reaction_20area_20function/Coordinate_20system>`
:name: parameters:Particles_202/Composition_20reaction/Reaction_20area_20function/Coordinate_20system
**Default value:** cartesian

**Pattern:** [Selection depth|cartesian|spherical ]

**Documentation:** A selection that determines the assumed coordinate system for the function variables. Allowed values are &lsquo;depth&rsquo;, &lsquo;cartesian&rsquo; and &lsquo;spherical&rsquo;. &lsquo;depth&rsquo; will create a function with only the first variable being is non-zero, and this first variable is interpreted as the depth of the point. &lsquo;spherical&rsquo; coordinates are interpreted as r,phi or r,phi,theta in 2d/3d, respectively, with theta being the polar angle.
::::

::::{dropdown} __Parameter:__ {ref}`Function constants<parameters:Particles_202/Composition_20reaction/Reaction_20area_20function/Function_20constants>`
:name: parameters:Particles_202/Composition_20reaction/Reaction_20area_20function/Function_20constants
**Default value:**

**Pattern:** [Anything]

**Documentation:** Sometimes it is convenient to use symbolic constants in the expression that describes the function, rather than having to use its numeric value everywhere the constant appears. These values can be defined using this parameter, in the form &lsquo;var1=value1, var2=value2, ...&rsquo;.

A typical example would be to set this runtime parameter to &lsquo;pi=3.1415926536&rsquo; and then use &lsquo;pi&rsquo; in the expression of the actual formula. (That said, for convenience this class actually defines both &lsquo;pi&rsquo; and &lsquo;Pi&rsquo; by default, but you get the idea.)
::::

::::{dropdown} __Parameter:__ {ref}`Function expression<parameters:Particles_202/Composition_20reaction/Reaction_20area_20function/Function_20expression>`
:name: parameters:Particles_202/Composition_20reaction/Reaction_20area_20function/Function_20expression
**Default value:** 0

**Pattern:** [Anything]

**Documentation:** The formula that denotes the function you want to evaluate for particular values of the independent variables. This expression may contain any of the usual operations such as addition or multiplication, as well as all of the common functions such as &lsquo;sin&rsquo; or &lsquo;cos&rsquo;. In addition, it may contain expressions like &lsquo;if(x>0, 1, -1)&rsquo; where the expression evaluates to the second argument if the first argument is true, and to the third argument otherwise. For a full overview of possible expressions accepted see the documentation of the muparser library at http://muparser.beltoforion.de/.

If the function you are describing represents a vector-valued function with multiple components, then separate the expressions for individual components by a semicolon.
::::

::::{dropdown} __Parameter:__ {ref}`Variable names<parameters:Particles_202/Composition_20reaction/Reaction_20area_20function/Variable_20names>`
:name: parameters:Particles_202/Composition_20reaction/Reaction_20area_20function/Variable_20names
**Default value:** x,y,t

**Pattern:** [Anything]

**Documentation:** The names of the variables as they will be used in the function, separated by commas. By default, the names of variables at which the function will be evaluated are &lsquo;x&rsquo; (in 1d), &lsquo;x,y&rsquo; (in 2d) or &lsquo;x,y,z&rsquo; (in 3d) for spatial coordinates and &lsquo;t&rsquo; for time. You can then use these variable names in your function expression and they will be replaced by the values of these variables at which the function is currently evaluated. However, you can also choose a different set of names for the independent variables at which to evaluate your function expression. For example, if you work in spherical coordinates, you may wish to set this input parameter to &lsquo;r,phi,theta,t&rsquo; and then use these variable names in your function expression.
::::

(parameters:Particles_202/Composition_20reaction/Reaction_20rate_20function)=
## **Subsection:** Particles 2 / Composition reaction / Reaction rate function
::::{dropdown} __Parameter:__ {ref}`Function constants<parameters:Particles_202/Composition_20reaction/Reaction_20rate_20function/Function_20constants>`
:name: parameters:Particles_202/Composition_20reaction/Reaction_20rate_20function/Function_20constants
**Default value:**

**Pattern:** [Anything]

**Documentation:** Sometimes it is convenient to use symbolic constants in the expression that describes the function, rather than having to use its numeric value everywhere the constant appears. These values can be defined using this parameter, in the form &lsquo;var1=value1, var2=value2, ...&rsquo;.

A typical example would be to set this runtime parameter to &lsquo;pi=3.1415926536&rsquo; and then use &lsquo;pi&rsquo; in the expression of the actual formula. (That said, for convenience this class actually defines both &lsquo;pi&rsquo; and &lsquo;Pi&rsquo; by default, but you get the idea.)
::::

::::{dropdown} __Parameter:__ {ref}`Function expression<parameters:Particles_202/Composition_20reaction/Reaction_20rate_20function/Function_20expression>`
:name: parameters:Particles_202/Composition_20reaction/Reaction_20rate_20function/Function_20expression
**Default value:** 1.

**Pattern:** [Anything]

**Documentation:** Expression for the change in value of the reactant and reaction product for each reaction, in dependence of the current values of reactant and reaction product. One expression for each reaction should be listed, separated by semicolons.
::::

::::{dropdown} __Parameter:__ {ref}`Variable names<parameters:Particles_202/Composition_20reaction/Reaction_20rate_20function/Variable_20names>`
:name: parameters:Particles_202/Composition_20reaction/Reaction_20rate_20function/Variable_20names
**Default value:** reactant,product,t

**Pattern:** [Anything]

**Documentation:** The names of the variables as they will be used in the function, separated by commas. Instead of spatial coordinates, the inputs for this function represent the value of the &lsquo;reactant&rsquo; and &lsquo;product&rsquo; compositions so that the value of the current composition can be used to calculate the change due to the reaction. Additionally, &lsquo;t&rsquo; represents the time. You can use these variable names in your function expression and they will be replaced by the values of these variables at which the function is currently evaluated. However, you can also choose a different set of names for the independent variables at which to evaluate your function expression.
::::

(parameters:Particles_202/Crust_20and_20lithosphere_20formation)=
## **Subsection:** Particles 2 / Crust and lithosphere formation
::::{dropdown} __Parameter:__ {ref}`Crustal thickness<parameters:Particles_202/Crust_20and_20lithosphere_20formation/Crustal_20thickness>`
:name: parameters:Particles_202/Crust_20and_20lithosphere_20formation/Crustal_20thickness
**Default value:** 7000

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** Thickness of the crustal layer generated at the surface. Units: \si{\meter}.
::::

::::{dropdown} __Parameter:__ {ref}`Harzburgite profile in lithosphere<parameters:Particles_202/Crust_20and_20lithosphere_20formation/Harzburgite_20profile_20in_20lithosphere>`
:name: parameters:Particles_202/Crust_20and_20lithosphere_20formation/Harzburgite_20profile_20in_20lithosphere
**Default value:** linear

**Pattern:** [Selection constant|linear ]

**Documentation:** Choose the profile used for the harzburgite fraction within the lithosphere. If set to constant, the harzburgite fraction is 100\% everywhere except where basalt is present. If set to linear, the harzburgite fraction is 100\% at the top of the lithosphere and decreases linearly to 0\% at the bottom of the lithosphere.
::::

::::{dropdown} __Parameter:__ {ref}`Lithosphere thickness<parameters:Particles_202/Crust_20and_20lithosphere_20formation/Lithosphere_20thickness>`
:name: parameters:Particles_202/Crust_20and_20lithosphere_20formation/Lithosphere_20thickness
**Default value:** 63000

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** Thickness of the lithosphere layer generated below the crust. Units: \si{\meter}.
::::

::::{dropdown} __Parameter:__ {ref}`Minimum upwelling angle for crust formation<parameters:Particles_202/Crust_20and_20lithosphere_20formation/Minimum_20upwelling_20angle_20for_20crust_20formation>`
:name: parameters:Particles_202/Crust_20and_20lithosphere_20formation/Minimum_20upwelling_20angle_20for_20crust_20formation
**Default value:** 30

**Pattern:** [Double 0...90 (inclusive)]

**Documentation:** The minimum upwelling angle required for a particle to be converted into crustal material. This angle is measured between the horizontal direction and the particle velocity vector and ranges from 0 to 90 degrees. A value of 0 means that all particles are converted into crust (basalt) as soon as they reach the required depth. A value of 90 means that only particles moving vertically upward are converted into crust (basalt). Units: \si{\degree}.
::::

::::{dropdown} __Parameter:__ {ref}`Minimum upwelling angle for lithosphere formation<parameters:Particles_202/Crust_20and_20lithosphere_20formation/Minimum_20upwelling_20angle_20for_20lithosphere_20formation>`
:name: parameters:Particles_202/Crust_20and_20lithosphere_20formation/Minimum_20upwelling_20angle_20for_20lithosphere_20formation
**Default value:** 30

**Pattern:** [Double 0...90 (inclusive)]

**Documentation:** The minimum upwelling angle required for a particle to be converted into lithospheric material. This angle is measured between the horizontal direction and the particle velocity vector and ranges from 0 to 90 degrees. A value of 0 means that all particles (except for particles with a basaltic composition) are converted into lithosphere (harzburgite) as soon as they reach the required depth. A value of 90 means that only particles (except for particles with a basaltic composition) moving vertically upward are converted into lithosphere (harzburgite). Units: \si{\degree}.
::::

(parameters:Particles_202/Crystal_20Preferred_20Orientation)=
## **Subsection:** Particles 2 / Crystal Preferred Orientation
::::{dropdown} __Parameter:__ {ref}`CPO derivatives algorithm<parameters:Particles_202/Crystal_20Preferred_20Orientation/CPO_20derivatives_20algorithm>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/CPO_20derivatives_20algorithm
**Default value:** Spin tensor

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** Options: Spin tensor, D-Rex 2004
::::

::::{dropdown} __Parameter:__ {ref}`Number of grains per particle<parameters:Particles_202/Crystal_20Preferred_20Orientation/Number_20of_20grains_20per_20particle>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Number_20of_20grains_20per_20particle
**Default value:** 50

**Pattern:** [Integer range 1...2147483647 (inclusive)]

**Documentation:** The number of grains of each different mineral each particle contains.
::::

::::{dropdown} __Parameter:__ {ref}`Property advection max iterations<parameters:Particles_202/Crystal_20Preferred_20Orientation/Property_20advection_20max_20iterations>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Property_20advection_20max_20iterations
**Default value:** 100

**Pattern:** [Integer range 0...2147483647 (inclusive)]

**Documentation:** The Backward Euler property advection method involve internal iterations. This option allows for setting the maximum number of iterations. Note that when the iteration is ended by the max iteration amount an assert is thrown.
::::

::::{dropdown} __Parameter:__ {ref}`Property advection method<parameters:Particles_202/Crystal_20Preferred_20Orientation/Property_20advection_20method>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Property_20advection_20method
**Default value:** Backward Euler

**Pattern:** [Anything]

**Documentation:** Options: Forward Euler, Backward Euler
::::

::::{dropdown} __Parameter:__ {ref}`Property advection tolerance<parameters:Particles_202/Crystal_20Preferred_20Orientation/Property_20advection_20tolerance>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Property_20advection_20tolerance
**Default value:** 1e-10

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** The Backward Euler property advection method involve internal iterations. This option allows for setting a tolerance. When the norm of tensor new - tensor old is smaller than this tolerance, the iteration is stopped.
::::

::::{dropdown} __Parameter:__ {ref}`Random number seed<parameters:Particles_202/Crystal_20Preferred_20Orientation/Random_20number_20seed>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Random_20number_20seed
**Default value:** 1

**Pattern:** [Integer range 0...2147483647 (inclusive)]

**Documentation:** The seed used to generate random numbers. This will make sure that results are reproducible as long as the problem is run with the same number of MPI processes. It is implemented as final seed = user seed + MPI Rank.
::::

(parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004)=
## **Subsection:** Particles 2 / Crystal Preferred Orientation / D-Rex 2004
::::{dropdown} __Parameter:__ {ref}`Exponents p<parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Exponents_20p>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Exponents_20p
**Default value:** 1.5

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** This is exponent p as defined in equation 11 of Kaminski et al., 2004.
::::

::::{dropdown} __Parameter:__ {ref}`Mobility<parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Mobility>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Mobility
**Default value:** 50

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** The dimensionless intrinsic grain boundary mobility for both olivine and enstatite.
::::

::::{dropdown} __Parameter:__ {ref}`Nucleation efficiency<parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Nucleation_20efficiency>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Nucleation_20efficiency
**Default value:** 5

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** This is the dimensionless nucleation rate as defined in equation 8 of Kaminski et al., 2004.
::::

::::{dropdown} __Parameter:__ {ref}`Stress exponents<parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Stress_20exponents>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Stress_20exponents
**Default value:** 3.5

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** This is the power law exponent that characterizes the rheology of the slip systems. It is used in equation 11 of Kaminski et al., 2004.
::::

::::{dropdown} __Parameter:__ {ref}`Threshold GBS<parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Threshold_20GBS>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Threshold_20GBS
**Default value:** 0.3

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** The Dimensionless Grain Boundary Sliding (GBS) threshold. This is a grain size threshold below which grains deform by GBS and become strain-free grains.
::::

::::{dropdown} __Parameter:__ {ref}`Volume fractions minerals<parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Volume_20fractions_20minerals>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/D_2dRex_202004/Volume_20fractions_20minerals
**Default value:** 0.5, 0.5

**Pattern:** [List of <[Double 0...MAX_DOUBLE (inclusive)]> of length 0...4294967295 (inclusive)]

**Documentation:** The volume fraction for the different minerals. There need to be the same amount of values as there are minerals
::::

(parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains)=
## **Subsection:** Particles 2 / Crystal Preferred Orientation / Initial grains
::::{dropdown} __Parameter:__ {ref}`CPX RRSS<parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/CPX_20RRSS>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/CPX_20RRSS
**Default value:** 1,5,5,1.5

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** The default RRSS values for CPX, used in fabric calculations.(preliminary results, pending further investigations).This list expects 4 entries separated by commas.Main slip systems from Bascou et al., 2002 JSG and Zhang et al., 2006 EPSL and from numerical experiments
::::

::::{dropdown} __Parameter:__ {ref}`Minerals<parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/Minerals>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/Minerals
**Default value:** Olivine: Karato 2008, Enstatite

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** This determines what minerals and fabrics or fabric selectors are used used for the LPO/CPO calculation. The options are Olivine: Passive, A-fabric, Olivine: B-fabric, Olivine: C-fabric, Olivine: D-fabric, Olivine: E-fabric, Olivine: Karato 2008 or Enstatite or CPX. Passive sets all RRSS entries to the maximum. The Karato 2008 selector selects a fabric based on stress and water content as defined in figure 4 of the Karato 2008 review paper (doi: 10.1146/annurev.earth.36.031207.124120).
::::

::::{dropdown} __Parameter:__ {ref}`Model name<parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/Model_20name>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/Model_20name
**Default value:** Uniform grains and random uniform rotations

**Pattern:** [Anything]

**Documentation:** The model used to initialize the CPO for all particles. Currently &rsquo;Uniform grains and random uniform rotations&rsquo; and &rsquo;World Builder&rsquo; are the only valid option.
::::

::::{dropdown} __Parameter:__ {ref}`OlivineD RRSS<parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/OlivineD_20RRSS>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/OlivineD_20RRSS
**Default value:** 3.,5.,1.e60,1.

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** Alternative RRSS values for Olivine D-type fabric when incorporating slip plane {0kl}, used in fabric calculations.(preliminary results, pending further investigations).This list expects 4 entries separated by commas.Main slip systems from Karato 2008 and Bystricky et al., 2001 and from numerical experiments
::::

::::{dropdown} __Parameter:__ {ref}`Volume fractions minerals<parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/Volume_20fractions_20minerals>`
:name: parameters:Particles_202/Crystal_20Preferred_20Orientation/Initial_20grains/Volume_20fractions_20minerals
**Default value:** 0.7, 0.3

**Pattern:** [List of <[Double 0...MAX_DOUBLE (inclusive)]> of length 0...4294967295 (inclusive)]

**Documentation:** The volume fractions for the different minerals. There need to be the same number of values as there are minerals. Note that the currently implemented scheme is incompressible and does not allow chemical interaction or the formation of new phases.
::::

(parameters:Particles_202/Elastic_20stress)=
## **Subsection:** Particles 2 / Elastic stress
::::{dropdown} __Parameter:__ {ref}`Particle stress value weight<parameters:Particles_202/Elastic_20stress/Particle_20stress_20value_20weight>`
:name: parameters:Particles_202/Elastic_20stress/Particle_20stress_20value_20weight
**Default value:** 1.0

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** The weight given to the value of the stress tensor components stored on the particles in the weighted average of those values and the values of the compositional fields evaluated on the particle location. The average is used in the Material Model inputs used to compute the reaction rates and to update the particle property with the reaction rates. In some cases, using the field values leads to more stable results.
::::

(parameters:Particles_202/Function)=
## **Subsection:** Particles 2 / Function
::::{dropdown} __Parameter:__ {ref}`Coordinate system<parameters:Particles_202/Function/Coordinate_20system>`
:name: parameters:Particles_202/Function/Coordinate_20system
**Default value:** cartesian

**Pattern:** [Selection cartesian|spherical|depth ]

**Documentation:** A selection that determines the assumed coordinate system for the function variables. Allowed values are &lsquo;cartesian&rsquo;, &lsquo;spherical&rsquo;, and &lsquo;depth&rsquo;. &lsquo;spherical&rsquo; coordinates are interpreted as r,phi or r,phi,theta in 2d/3d respectively with theta being the polar angle. &lsquo;depth&rsquo; will create a function, in which only the first parameter is non-zero, which is interpreted to be the depth of the point.
::::

::::{dropdown} __Parameter:__ {ref}`Function constants<parameters:Particles_202/Function/Function_20constants>`
:name: parameters:Particles_202/Function/Function_20constants
**Default value:**

**Pattern:** [Anything]

**Documentation:** Sometimes it is convenient to use symbolic constants in the expression that describes the function, rather than having to use its numeric value everywhere the constant appears. These values can be defined using this parameter, in the form &lsquo;var1=value1, var2=value2, ...&rsquo;.

A typical example would be to set this runtime parameter to &lsquo;pi=3.1415926536&rsquo; and then use &lsquo;pi&rsquo; in the expression of the actual formula. (That said, for convenience this class actually defines both &lsquo;pi&rsquo; and &lsquo;Pi&rsquo; by default, but you get the idea.)
::::

::::{dropdown} __Parameter:__ {ref}`Function expression<parameters:Particles_202/Function/Function_20expression>`
:name: parameters:Particles_202/Function/Function_20expression
**Default value:** 0

**Pattern:** [Anything]

**Documentation:** The formula that denotes the function you want to evaluate for particular values of the independent variables. This expression may contain any of the usual operations such as addition or multiplication, as well as all of the common functions such as &lsquo;sin&rsquo; or &lsquo;cos&rsquo;. In addition, it may contain expressions like &lsquo;if(x>0, 1, -1)&rsquo; where the expression evaluates to the second argument if the first argument is true, and to the third argument otherwise. For a full overview of possible expressions accepted see the documentation of the muparser library at http://muparser.beltoforion.de/.

If the function you are describing represents a vector-valued function with multiple components, then separate the expressions for individual components by a semicolon.
::::

::::{dropdown} __Parameter:__ {ref}`Number of components<parameters:Particles_202/Function/Number_20of_20components>`
:name: parameters:Particles_202/Function/Number_20of_20components
**Default value:** 1

**Pattern:** [Integer range 0...2147483647 (inclusive)]

**Documentation:** The number of function components where each component is described by a function expression delimited by a &rsquo;;&rsquo;.
::::

::::{dropdown} __Parameter:__ {ref}`Variable names<parameters:Particles_202/Function/Variable_20names>`
:name: parameters:Particles_202/Function/Variable_20names
**Default value:** x,y,t

**Pattern:** [Anything]

**Documentation:** The names of the variables as they will be used in the function, separated by commas. By default, the names of variables at which the function will be evaluated are &lsquo;x&rsquo; (in 1d), &lsquo;x,y&rsquo; (in 2d) or &lsquo;x,y,z&rsquo; (in 3d) for spatial coordinates and &lsquo;t&rsquo; for time. You can then use these variable names in your function expression and they will be replaced by the values of these variables at which the function is currently evaluated. However, you can also choose a different set of names for the independent variables at which to evaluate your function expression. For example, if you work in spherical coordinates, you may wish to set this input parameter to &lsquo;r,phi,theta,t&rsquo; and then use these variable names in your function expression.
::::

(parameters:Particles_202/General_20composition_20reaction)=
## **Subsection:** Particles 2 / General composition reaction
::::{dropdown} __Parameter:__ {ref}`Selected compositional fields<parameters:Particles_202/General_20composition_20reaction/Selected_20compositional_20fields>`
:name: parameters:Particles_202/General_20composition_20reaction/Selected_20compositional_20fields
**Default value:** all

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** A list that determines which compositional fields are stored for particles in this particle manager. The value &rsquo;all&rsquo; selects every compositional field.
::::

(parameters:Particles_202/Generator)=
## **Subsection:** Particles 2 / Generator
(parameters:Particles_202/Generator/Ascii_20file)=
## **Subsection:** Particles 2 / Generator / Ascii file
::::{dropdown} __Parameter:__ {ref}`Data directory<parameters:Particles_202/Generator/Ascii_20file/Data_20directory>`
:name: parameters:Particles_202/Generator/Ascii_20file/Data_20directory
**Default value:** $ASPECT_SOURCE_DIR/data/particle/generator/ascii/

**Pattern:** [DirectoryName]

**Documentation:** The name of a directory that contains the particle data. This path may either be absolute (if starting with a &rsquo;/&rsquo;) or relative to the current directory. The path may also include the special text &rsquo;$ASPECT_SOURCE_DIR&rsquo; which will be interpreted as the path in which the ASPECT source files were located when ASPECT was compiled. This interpretation allows, for example, to reference files located in the &lsquo;data/&rsquo; subdirectory of ASPECT.
::::

::::{dropdown} __Parameter:__ {ref}`Data file name<parameters:Particles_202/Generator/Ascii_20file/Data_20file_20name>`
:name: parameters:Particles_202/Generator/Ascii_20file/Data_20file_20name
**Default value:** particle.dat

**Pattern:** [Anything]

**Documentation:** The name of the particle file.
::::

(parameters:Particles_202/Generator/Probability_20density_20function)=
## **Subsection:** Particles 2 / Generator / Probability density function
::::{dropdown} __Parameter:__ {ref}`Function constants<parameters:Particles_202/Generator/Probability_20density_20function/Function_20constants>`
:name: parameters:Particles_202/Generator/Probability_20density_20function/Function_20constants
**Default value:**

**Pattern:** [Anything]

**Documentation:** Sometimes it is convenient to use symbolic constants in the expression that describes the function, rather than having to use its numeric value everywhere the constant appears. These values can be defined using this parameter, in the form &lsquo;var1=value1, var2=value2, ...&rsquo;.

A typical example would be to set this runtime parameter to &lsquo;pi=3.1415926536&rsquo; and then use &lsquo;pi&rsquo; in the expression of the actual formula. (That said, for convenience this class actually defines both &lsquo;pi&rsquo; and &lsquo;Pi&rsquo; by default, but you get the idea.)
::::

::::{dropdown} __Parameter:__ {ref}`Function expression<parameters:Particles_202/Generator/Probability_20density_20function/Function_20expression>`
:name: parameters:Particles_202/Generator/Probability_20density_20function/Function_20expression
**Default value:** 1.0

**Pattern:** [Anything]

**Documentation:** The formula that denotes the spatially variable probability density function. This expression may contain any of the usual operations such as addition or multiplication, as well as all of the common functions such as &lsquo;sin&rsquo; or &lsquo;cos&rsquo;. In addition, it may contain expressions like &lsquo;if(x>0, 1, 0)&rsquo; where the expression evaluates to the second argument if the first argument is true, and to the third argument otherwise; this example would result in no particles at all in that part of the domain where $x==0$, and a constant particle density in the rest of the domain. For a full overview of possible expressions accepted see the documentation of the muparser library at http://muparser.beltoforion.de/. Note that the function has to be non-negative everywhere in the domain, and needs to be positive in at least some parts of the domain.
::::

::::{dropdown} __Parameter:__ {ref}`Number of particles<parameters:Particles_202/Generator/Probability_20density_20function/Number_20of_20particles>`
:name: parameters:Particles_202/Generator/Probability_20density_20function/Number_20of_20particles
**Default value:** 1000

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** Total number of particles to create (not per processor or per element). The number is parsed as a floating point number (so that one can specify, for example, &rsquo;1e4&rsquo; particles) but it is interpreted as an integer, of course.
::::

::::{dropdown} __Parameter:__ {ref}`Random cell selection<parameters:Particles_202/Generator/Probability_20density_20function/Random_20cell_20selection>`
:name: parameters:Particles_202/Generator/Probability_20density_20function/Random_20cell_20selection
**Default value:** true

**Pattern:** [Bool]

**Documentation:** If true, particle numbers per cell are calculated randomly according to their respective probability density. This means particle numbers per cell can deviate statistically from the integral of the probability density. If false, first determine how many particles each cell should have based on the integral of the density over each of the cells, and then once we know how many particles we want on each cell, choose their locations randomly within each cell.
::::

::::{dropdown} __Parameter:__ {ref}`Random number seed<parameters:Particles_202/Generator/Probability_20density_20function/Random_20number_20seed>`
:name: parameters:Particles_202/Generator/Probability_20density_20function/Random_20number_20seed
**Default value:** 5432

**Pattern:** [Integer range 0...2147483647 (inclusive)]

**Documentation:** The seed for the random number generator that controls the particle generation. Keep constant to generate identical particle distributions in subsequent model runs. Change to get a different distribution. In parallel computations the seed is further modified on each process to ensure different particle patterns on different processes. Note that the number of particles per processor is not affected by the seed.
::::

::::{dropdown} __Parameter:__ {ref}`Variable names<parameters:Particles_202/Generator/Probability_20density_20function/Variable_20names>`
:name: parameters:Particles_202/Generator/Probability_20density_20function/Variable_20names
**Default value:** x,y,t

**Pattern:** [Anything]

**Documentation:** The names of the variables as they will be used in the function, separated by commas. By default, the names of variables at which the function will be evaluated are &lsquo;x&rsquo; (in 1d), &lsquo;x,y&rsquo; (in 2d) or &lsquo;x,y,z&rsquo; (in 3d) for spatial coordinates and &lsquo;t&rsquo; for time. You can then use these variable names in your function expression and they will be replaced by the values of these variables at which the function is currently evaluated. However, you can also choose a different set of names for the independent variables at which to evaluate your function expression. For example, if you work in spherical coordinates, you may wish to set this input parameter to &lsquo;r,phi,theta,t&rsquo; and then use these variable names in your function expression.
::::

(parameters:Particles_202/Generator/Random_20uniform)=
## **Subsection:** Particles 2 / Generator / Random uniform
::::{dropdown} __Parameter:__ {ref}`Number of particles<parameters:Particles_202/Generator/Random_20uniform/Number_20of_20particles>`
:name: parameters:Particles_202/Generator/Random_20uniform/Number_20of_20particles
**Default value:** 1000

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** Total number of particles to create (not per processor or per element). The number is parsed as a floating point number (so that one can specify, for example, &rsquo;1e4&rsquo; particles) but it is interpreted as an integer, of course.
::::

::::{dropdown} __Parameter:__ {ref}`Random cell selection<parameters:Particles_202/Generator/Random_20uniform/Random_20cell_20selection>`
:name: parameters:Particles_202/Generator/Random_20uniform/Random_20cell_20selection
**Default value:** true

**Pattern:** [Bool]

**Documentation:** If true, particle numbers per cell are calculated randomly according to their respective probability density. This means particle numbers per cell can deviate statistically from the integral of the probability density. If false, first determine how many particles each cell should have based on the integral of the density over each of the cells, and then once we know how many particles we want on each cell, choose their locations randomly within each cell.
::::

::::{dropdown} __Parameter:__ {ref}`Random number seed<parameters:Particles_202/Generator/Random_20uniform/Random_20number_20seed>`
:name: parameters:Particles_202/Generator/Random_20uniform/Random_20number_20seed
**Default value:** 5432

**Pattern:** [Integer range 0...2147483647 (inclusive)]

**Documentation:** The seed for the random number generator that controls the particle generation. Keep constant to generate identical particle distributions in subsequent model runs. Change to get a different distribution. In parallel computations the seed is further modified on each process to ensure different particle patterns on different processes. Note that the number of particles per processor is not affected by the seed.
::::

(parameters:Particles_202/Generator/Reference_20cell)=
## **Subsection:** Particles 2 / Generator / Reference cell
::::{dropdown} __Parameter:__ {ref}`Number of particles per cell per direction<parameters:Particles_202/Generator/Reference_20cell/Number_20of_20particles_20per_20cell_20per_20direction>`
:name: parameters:Particles_202/Generator/Reference_20cell/Number_20of_20particles_20per_20cell_20per_20direction
**Default value:** 2

**Pattern:** [List of <[Integer range 1...2147483647 (inclusive)]> of length 0...4294967295 (inclusive)]

**Documentation:** List of number of particles to create per cell and spatial dimension. The size of the list is the number of spatial dimensions. If only one value is given, then each spatial dimension is set to the same value. The list of numbers are parsed as a floating point number (so that one can specify, for example, &rsquo;1e4&rsquo; particles) but it is interpreted as an integer, of course.
::::

(parameters:Particles_202/Generator/Uniform_20box)=
## **Subsection:** Particles 2 / Generator / Uniform box
::::{dropdown} __Parameter:__ {ref}`Maximum x<parameters:Particles_202/Generator/Uniform_20box/Maximum_20x>`
:name: parameters:Particles_202/Generator/Uniform_20box/Maximum_20x
**Default value:** 1.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** Maximum x coordinate for the region of particles.
::::

::::{dropdown} __Parameter:__ {ref}`Maximum y<parameters:Particles_202/Generator/Uniform_20box/Maximum_20y>`
:name: parameters:Particles_202/Generator/Uniform_20box/Maximum_20y
**Default value:** 1.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** Maximum y coordinate for the region of particles.
::::

::::{dropdown} __Parameter:__ {ref}`Maximum z<parameters:Particles_202/Generator/Uniform_20box/Maximum_20z>`
:name: parameters:Particles_202/Generator/Uniform_20box/Maximum_20z
**Default value:** 1.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** Maximum z coordinate for the region of particles.
::::

::::{dropdown} __Parameter:__ {ref}`Minimum x<parameters:Particles_202/Generator/Uniform_20box/Minimum_20x>`
:name: parameters:Particles_202/Generator/Uniform_20box/Minimum_20x
**Default value:** 0.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** Minimum x coordinate for the region of particles.
::::

::::{dropdown} __Parameter:__ {ref}`Minimum y<parameters:Particles_202/Generator/Uniform_20box/Minimum_20y>`
:name: parameters:Particles_202/Generator/Uniform_20box/Minimum_20y
**Default value:** 0.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** Minimum y coordinate for the region of particles.
::::

::::{dropdown} __Parameter:__ {ref}`Minimum z<parameters:Particles_202/Generator/Uniform_20box/Minimum_20z>`
:name: parameters:Particles_202/Generator/Uniform_20box/Minimum_20z
**Default value:** 0.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** Minimum z coordinate for the region of particles.
::::

::::{dropdown} __Parameter:__ {ref}`Number of particles<parameters:Particles_202/Generator/Uniform_20box/Number_20of_20particles>`
:name: parameters:Particles_202/Generator/Uniform_20box/Number_20of_20particles
**Default value:** 1000

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** Total number of particles to create (not per processor or per element). The number is parsed as a floating point number (so that one can specify, for example, &rsquo;1e4&rsquo; particles) but it is interpreted as an integer, of course.
::::

(parameters:Particles_202/Generator/Uniform_20radial)=
## **Subsection:** Particles 2 / Generator / Uniform radial
::::{dropdown} __Parameter:__ {ref}`Center x<parameters:Particles_202/Generator/Uniform_20radial/Center_20x>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Center_20x
**Default value:** 0.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** x coordinate for the center of the spherical region, where particles are generated.
::::

::::{dropdown} __Parameter:__ {ref}`Center y<parameters:Particles_202/Generator/Uniform_20radial/Center_20y>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Center_20y
**Default value:** 0.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** y coordinate for the center of the spherical region, where particles are generated.
::::

::::{dropdown} __Parameter:__ {ref}`Center z<parameters:Particles_202/Generator/Uniform_20radial/Center_20z>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Center_20z
**Default value:** 0.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** z coordinate for the center of the spherical region, where particles are generated.
::::

::::{dropdown} __Parameter:__ {ref}`Maximum latitude<parameters:Particles_202/Generator/Uniform_20radial/Maximum_20latitude>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Maximum_20latitude
**Default value:** 180.

**Pattern:** [Double 0...180 (inclusive)]

**Documentation:** Maximum latitude coordinate for the region of particles in degrees. Measured from the center position, and from the north pole.
::::

::::{dropdown} __Parameter:__ {ref}`Maximum longitude<parameters:Particles_202/Generator/Uniform_20radial/Maximum_20longitude>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Maximum_20longitude
**Default value:** 360.

**Pattern:** [Double -180...360 (inclusive)]

**Documentation:** Maximum longitude coordinate for the region of particles in degrees. Measured from the center position.
::::

::::{dropdown} __Parameter:__ {ref}`Maximum radius<parameters:Particles_202/Generator/Uniform_20radial/Maximum_20radius>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Maximum_20radius
**Default value:** 1.

**Pattern:** [Double -MAX_DOUBLE...MAX_DOUBLE (inclusive)]

**Documentation:** Maximum radial coordinate for the region of particles. Measured from the center position.
::::

::::{dropdown} __Parameter:__ {ref}`Minimum latitude<parameters:Particles_202/Generator/Uniform_20radial/Minimum_20latitude>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Minimum_20latitude
**Default value:** 0.

**Pattern:** [Double 0...180 (inclusive)]

**Documentation:** Minimum latitude coordinate for the region of particles in degrees. Measured from the center position, and from the north pole.
::::

::::{dropdown} __Parameter:__ {ref}`Minimum longitude<parameters:Particles_202/Generator/Uniform_20radial/Minimum_20longitude>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Minimum_20longitude
**Default value:** 0.

**Pattern:** [Double -180...360 (inclusive)]

**Documentation:** Minimum longitude coordinate for the region of particles in degrees. Measured from the center position.
::::

::::{dropdown} __Parameter:__ {ref}`Minimum radius<parameters:Particles_202/Generator/Uniform_20radial/Minimum_20radius>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Minimum_20radius
**Default value:** 0.

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** Minimum radial coordinate for the region of particles. Measured from the center position.
::::

::::{dropdown} __Parameter:__ {ref}`Number of particles<parameters:Particles_202/Generator/Uniform_20radial/Number_20of_20particles>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Number_20of_20particles
**Default value:** 1000

**Pattern:** [Double 0...MAX_DOUBLE (inclusive)]

**Documentation:** Total number of particles to create (not per processor or per element). The number is parsed as a floating point number (so that one can specify, for example, &rsquo;1e4&rsquo; particles) but it is interpreted as an integer, of course.
::::

::::{dropdown} __Parameter:__ {ref}`Radial layers<parameters:Particles_202/Generator/Uniform_20radial/Radial_20layers>`
:name: parameters:Particles_202/Generator/Uniform_20radial/Radial_20layers
**Default value:** 1

**Pattern:** [Integer range 1...2147483647 (inclusive)]

**Documentation:** The number of radial shells of particles that will be generated around the central point.
::::

(parameters:Particles_202/Initial_20composition)=
## **Subsection:** Particles 2 / Initial composition
::::{dropdown} __Parameter:__ {ref}`Selected compositional fields<parameters:Particles_202/Initial_20composition/Selected_20compositional_20fields>`
:name: parameters:Particles_202/Initial_20composition/Selected_20compositional_20fields
**Default value:** all

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** A list that determines which compositional fields to track on this particle manager. The default value &rsquo;all&rsquo; means every composition field is tracked on every particle manager.
::::

(parameters:Particles_202/Integrator)=
## **Subsection:** Particles 2 / Integrator
(parameters:Particles_202/Integrator/RK2)=
## **Subsection:** Particles 2 / Integrator / RK2
::::{dropdown} __Parameter:__ {ref}`Higher order accurate in time<parameters:Particles_202/Integrator/RK2/Higher_20order_20accurate_20in_20time>`
:name: parameters:Particles_202/Integrator/RK2/Higher_20order_20accurate_20in_20time
**Default value:** true

**Pattern:** [Bool]

**Documentation:** Whether to correctly evaluate old and current velocity solution to reach higher-order accuracy in time. If set to &rsquo;false&rsquo; only the old velocity solution is evaluated to simulate a first order method in time. This is only recommended for benchmark purposes.
::::

(parameters:Particles_202/Interpolator)=
## **Subsection:** Particles 2 / Interpolator
(parameters:Particles_202/Interpolator/Linear_20least_20squares)=
## **Subsection:** Particles 2 / Interpolator / Linear least squares
::::{dropdown} __Parameter:__ {ref}`Use boundary extrapolation<parameters:Particles_202/Interpolator/Linear_20least_20squares/Use_20boundary_20extrapolation>`
:name: parameters:Particles_202/Interpolator/Linear_20least_20squares/Use_20boundary_20extrapolation
**Default value:** false

**Pattern:** [List of <[Bool]> of length 0...4294967295 (inclusive)]

**Documentation:** Extends the range used by &rsquo;Use linear least squares limiter&rsquo; by linearly interpolating values at cell boundaries from neighboring cells. If more than one value is given, it will be treated as a list with one component per particle property. Enabling &rsquo;Use boundary extrapolation&rsquo; requires enabling &rsquo;Use linear least squares limiter&rsquo;.
::::

::::{dropdown} __Parameter:__ {ref}`Use linear least squares limiter<parameters:Particles_202/Interpolator/Linear_20least_20squares/Use_20linear_20least_20squares_20limiter>`
:name: parameters:Particles_202/Interpolator/Linear_20least_20squares/Use_20linear_20least_20squares_20limiter
**Default value:** true

**Pattern:** [List of <[Bool]> of length 0...4294967295 (inclusive)]

**Documentation:** Limit the interpolation of particle properties onto the cell, so that the value of each property is no smaller than its minimum and no larger than its maximum on the particles of each cell, and the average of neighboring cells. If more than one value is given, it will be treated as a list with one component per particle property.
::::

(parameters:Particles_202/Interpolator/Quadratic_20least_20squares)=
## **Subsection:** Particles 2 / Interpolator / Quadratic least squares
::::{dropdown} __Parameter:__ {ref}`Use boundary extrapolation<parameters:Particles_202/Interpolator/Quadratic_20least_20squares/Use_20boundary_20extrapolation>`
:name: parameters:Particles_202/Interpolator/Quadratic_20least_20squares/Use_20boundary_20extrapolation
**Default value:** false

**Pattern:** [List of <[Bool]> of length 0...4294967295 (inclusive)]

**Documentation:** Extends the range used by &rsquo;Use quadratic least squares limiter&rsquo; by linearly interpolating values at cell boundaries from neighboring cells. If more than one value is given, it will be treated as a list with one component per particle property. Enabling &rsquo;Use boundary extrapolation&rsquo; requires enabling &rsquo;Use quadratic least squares limiter&rsquo;.
::::

::::{dropdown} __Parameter:__ {ref}`Use quadratic least squares limiter<parameters:Particles_202/Interpolator/Quadratic_20least_20squares/Use_20quadratic_20least_20squares_20limiter>`
:name: parameters:Particles_202/Interpolator/Quadratic_20least_20squares/Use_20quadratic_20least_20squares_20limiter
**Default value:** true

**Pattern:** [List of <[Bool]> of length 0...4294967295 (inclusive)]

**Documentation:** Limit the interpolation of particle properties onto the cell, so that the value of each property is no smaller than its minimum and no larger than its maximum on the particles of each cell, and the average of neighboring cells. If more than one value is given, it will be treated as a list with one component per particle property.
::::

(parameters:Particles_202/Interpolator/Quaternion_20average)=
## **Subsection:** Particles 2 / Interpolator / Quaternion average
::::{dropdown} __Parameter:__ {ref}`Base interpolation scheme<parameters:Particles_202/Interpolator/Quaternion_20average/Base_20interpolation_20scheme>`
:name: parameters:Particles_202/Interpolator/Quaternion_20average/Base_20interpolation_20scheme
**Default value:** cell average

**Pattern:** [Selection cell average|distance weighted average|harmonic average|linear least squares|nearest neighbor|quadratic least squares|quaternion average ]

**Documentation:** Scheme used to interpolate all properties except quaternions.
::::

::::{dropdown} __Parameter:__ {ref}`Symmetry group<parameters:Particles_202/Interpolator/Quaternion_20average/Symmetry_20group>`
:name: parameters:Particles_202/Interpolator/Quaternion_20average/Symmetry_20group
**Default value:** triclinic

**Pattern:** [List of <[Anything]> of length 0...4294967295 (inclusive)]

**Documentation:** Options: triclinic, orthorhombic. This determines which symmetry operators are used to project rotations into the fundamental zone of the respective symmetry group. triclinic: equates to no symmetry or the identity as the only symmetry operator. In this case a standard average for rotations represented by quaternions is used; see Markley et al. 2007. orthorhombic: symmetry group with 4 symmetry elements. In this case an experimental algorithm to take into account crystal symmetry is used.
::::

(parameters:Particles_202/Melt_20particle)=
## **Subsection:** Particles 2 / Melt particle
::::{dropdown} __Parameter:__ {ref}`Threshold for melt presence<parameters:Particles_202/Melt_20particle/Threshold_20for_20melt_20presence>`
:name: parameters:Particles_202/Melt_20particle/Threshold_20for_20melt_20presence
**Default value:** 1e-3

**Pattern:** [Double 0...1 (inclusive)]

**Documentation:** The minimum porosity that has to be present at the position of a particle for it to be considered a melt particle (in the sense that the melt presence property is set to 1).
::::
