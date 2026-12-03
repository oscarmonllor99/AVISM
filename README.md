# AVISM: Algorithm for Void Identification in coSMology

## About

Developed at the Departament d'Astronomia i Astrofísica of Universitat de València by Óscar Monllor-Berbegal in collaboration with David Vallés-Pérez, Susana Planelles and Vicent Quilis. This work has been supported by the European Union NextGenerationEU (PRTR-C17.I1), the Spanish Ministerio de Ciencia e Innovación(ASFAE/2022/001 and PID2022-138855NB-C33), the Generalitat Valenciana (CIPROM/2022/49), and Óscar Monllor-Berbegal acknowledges support from Universitat de València through an Atracció de Talent fellowship.

Citation: _Monllor-Berbegal et al. 2025_ ([A&A](https://doi.org/10.1051/0004-6361/202554513)). 

## Index of contents 

1. [Brief description](#brief-description)

2. [Repository organisation](#repository-organisation)

3. [Installation](#installation)

4. [Running the code](#running-the-code)

5. [Input](#input)

6. [Code configuration](#code-configuration)

7. [Output](#output)


## Brief description

**AVISM** is a void finder algorithm combining both geometrical and dynamical information in order to identify voids within a specific input region in which a given set of particles (or a grid) have matter (density) and velocities well defined. It is able to handle cosmological simulation outputs, dark matter halo catalogues and galaxy surveys as inputs. To do so, it interpolates the data onto a uniform grid by means of an efficient parallel k-d tree implementation, allowing the code to calculate each cell particle neighbours quickly. With the density and velocity fields defined on the grid, the code performs three main steps to identify voids:

1. All cells satysfing $\delta > \delta_1$ and $\nabla \cdot \mathbf{v} > 0$ are marked as potential void centres.
2. These cells are expanded, starting from the cell with maximum divergence in descending order, until one of the following criteria is fulfilled:
    * $|\nabla\delta| > |\nabla\delta|_\text{th}$
    * $\nabla \cdot \mathbf{v} < \nabla \cdot \mathbf{v}_\text{th}$
    * $\delta > \delta_\text{2}$
3. After the previous step, the code obtains a set of overlapping cubes covering all regions potentially belonging to a void. The next step consists of merging these cubes in a volume-ordered way, starting with the biggest, such that voids are built all synchronously, starting by the core regions (biggest cubes) until reaching the boundaries (smaller cubes).

This process can be repeated at different levels of resolution using finer grids, leading to a list of voids-in-voids. The void finder characteristics, several applications (mock test, cosmological simulation data and galaxy surveys), and a thorough comparison with other void finders can be found in _Monllor-Berbegal et al. 2025_. 

## Repository organisation

The source code can be found inside the `src` folder with all `.f90` files. Several `Python` tools are provided inside the `tools` folder. These are examples to handle simulated and galaxy survey data in order to prepare a proper input for the void finder. Inside `test1` one can find the source code used to create the mock voids test described in _Monllor-Berbegal et al. 2025_. Finally, the `config` folder contains `voids.dat`, which is the main configuration file provided to the code. We also give an example `Makefile` and `run.sh` in order to properly compile and execute the code.

## Installation

### Download

Clone the repository into the desired directory by running:

```
git clone https://github.com/oscarmonllor99/AVISM.git
```

Then access the root directory:

```
cd AVISM-main
```

### Dependencies

Our code needs few dependencies: a Fortran compiler and OpenMP for shared-memory parallelisation.

* [gfortran](https://gcc.gnu.org/wiki/GFortran)
* [OpenMP](https://www.openmp.org/)
* (optional) [HDF5](https://www.hdfgroup.org/solutions/hdf5/)

HDF5 is only used for some kind of input data, such as reading directly from Gadget-like outputs.

### Make

We already provide a Makefile example for compiling the code. Inside the root directory, the `src` and `bin` folders should exist. Inside `src`, all source files used to compile the code can be found. The `bin` folder, which will be automatically created when compiling, will contain all `.o` (object files) created. Taking this into account, the code can be directly compiled as follows:

```
make COMP=1
```

This option utilises the `gfortran` compiler together with the following flags: `-O2 -mcmodel=medium -fopenmp -mieee-fp -ftree-vectorize -march=native -funroll-loops`

A debugging option is also provided:

```
make COMP=2
```

This choice also uses `gfortran` together with the following flags: `-O0 -g -mcmodel=medium -fopenmp -mieee-fp -ftree-vectorize -march=native -fcheck=all -fbounds-check -fbacktrace -ffpe-trap=invalid,zero,overflow` 

Both options will create the `avism.x` executable inside the root directory. By default, the code will choose `COMP=1` if no value for `COMP` is provided when compiling.

**The `Makefile` can be customised if the user needs another `Fortran` compiler (e.g., `ifort`) or other flag configuration.**

Furthermore, two more compilation options are available: `HDF5` (defaults to 0) and `PERIODIC` (defaults to 0). The first specifies if the [HDF5](https://www.hdfgroup.org/) library is needed (`HDF5=1`) to read the input data. At the time of writing, the code only needs HDF5 if an Gadget-like output is used as input for the void finder. The second tells the code to use periodic boundary conditions (`PERIODIC=1`) if the input data requires it (e.g., entire cosmological simulation boxes).

This would be a compilation example with periodic boundary conditions and debugging:

```
make COMP=2 PERIODIC=1
```

This would be a compilation example with `HDF5` included (see `COMP=1` is not needed, as it is the default)

```
make HDF5=1
```

Lastly, [HDF5](https://www.hdfgroup.org/) has to be properly linked inside the `Makefile` if `HDF5=1`. The user may have to change the following lines, telling the compiler where the HDF5 `include` and `lib` folders are located:

```
ifeq ($(HDF5),1)
 INC += -I/usr/include/hdf5/serial/
 LIBS += -L/usr/lib/x86_64-linux-gnu/hdf5/serial/ -lhdf5_serial_fortran -lhdf5hl_fortran
endif
```

## Running the code

In order to run the code, the user needs to execute `avism.x` with a suitable memory and parallelisation (OpenMP) configuration. The `run.sh` file exemplifies this, with a proper setup for most **AVISM** application cases. If a large grid is used (say $1024^3$ cells) or a huge number of particles is provided to the code (more than $10^9$), the user may need to modify some parameters like `stacksize` or `memoryuse`.

## Input data

As of today, the code allows for 4 different types of input:

1. **MASCLET input:** `Option 0`
   
   Since the code was originally conceived to find voids within the MASCLET simulation outputs, this input option is still supported. Furthermore, extending it to other adaptive-mesh refinement (AMR) codes should be straightforward. If this option is chosen, the void finder transforms the AMR grid into a uniform representation with the required resolution. Also, if this input is chosen, input files should be inside `path_to_AVISM/simu_masclet`.

2. **Particle input:** `Option 1`
   
   In order to extend its applicability, we implement the `particle.f90` and `kdtree.f90` modules to process particle data. The code transforms particle fields (masses and velocities) onto a uniform grid representation by leveraging an efficient k-d tree implementation, enabling fast neighbour searches for each cell. Inside the `tools` and `test1` directories the user can find examples for preparing particle data as input for the void finder. The particle input must have the following structure:

   * `int64: N, float32: ZETA` 
   * `float32(1:N): X` (Mpc)
   * `float32(1:N): Y` (Mpc)
   * `float32(1:N): Z` (Mpc)
   * `float32(1:N): V_x` (km/s)
   * `float32(1:N): V_y` (km/s)
   * `float32(1:N): V_z` (km/s)
   * `float32(1:N): M` ($M_{\odot}$)

   Being `N` the total number of particles, `ZETA` the redshift corresponding to the snapshot and `X, Y, Z`, `V_x, V_y, V_z`, `M` the position, velocity and mass of each particle. If points do not belong to the same time hypersurface (e.g a galaxy survey), `ZETA` can be understood as the mean redshift.

   In the particular case when particle velocities are unknown (for instance, in a galaxy survey), the user can specify this situation in `config/voids.dat` and linear theory will be applied to compute the velocity divergence field. In that case, the input must contain the following information:

   * `int64: N, float32: ZETA` 
   * `float32(1:N): X` (Mpc)
   * `float32(1:N): Y` (Mpc)
   * `float32(1:N): Z` (Mpc)
   * `float32(1:N): M` ($M_{\odot}$)

   When this type of input is selected, the code expects a `bin_file_partXXXXX` binary file. The user must specify an `iteration` or `snapshot` number `XXXXX`, as this allows the code to be run on several iterations without stopping. If this feature is not needed (for example analysing a galaxy survey), one can simply provide **AVISM** with a bin_file_part00001 file and tell the code to find voids just in iteration `1`. Moreover, `bin_file_partXXXXX` files must be inside the `path_to_AVISM/input_data` directory.

   **All particle positions `x,y,z` must lie in the `(-L/2, L/2)` range, with `L` the side of the data cube. This is especially important if `PERIODIC=1`, as periodicity will be assumed in the `(-L/2, L/2)` range for all three cartesian directions.**

   The python script `tools/uchuu2avism.py` serves as an example to properly prepare a particle input from a simulation output (in this case, a halo catalogue from [Mini-Uchuu](https://www.skiesanduniverses.org/Simulations/Uchuu/). Similarly, `tools/galaxy_survey.py` shows how to prepare a simple galaxy survey input (2MRS [John P. Huchra et al 2012 ApJS 199 26](https://iopscience.iop.org/article/10.1088/0067-0049/199/2/26) in that case), although we strongly recommend preprocessing galaxy surveys with external tools such as [CORAS](https://github.com/rlilow/CORAS), [Neural Networks](https://github.com/rlilow/2MRS-NeuralNet), or utilising constrained simulations of the Local Universe (e.g., see [Manticore-Local](https://arxiv.org/abs/2505.10682)) to obtain full reconstructions/descriptions of the density and velocity fields (non-linear in the last two examples), thus allowing to fully leverage the void finder capabilities.

   Finally, it must be pointed out that this kind of input allows for the identification of voids within galaxy surveys that haven't been previously processed by a grid reconstruction tool. If this is the case, one must specify `SURVEY=1` in the `Type of data to process` section of the configuration file. For this scenario, the code expects the `rands.dat` and `mask.dat` files inside the `input_data` folder. Inside the `tools` folder, we provide a Fortran code to create the `mask.dat` file from randoms. The randoms file `rands.dat` file should be structured as follows:
   
   ```
   int32: nrand
   float32(1:NX,1:NY,1:NZ): xrand
   float32(1:NX,1:NY,1:NZ): yrand
   float32(1:NX,1:NY,1:NZ): zrand
   float32(1:NX,1:NY,1:NZ): Wrand
   ```
   with `nrand` the number of randoms, `(xrand,yrand,zrand)` their 3D position and `Wrand` the random weights, if applicable. Note that a `prepare_rands.py` file is also present in `tools/survey_rands` to demonstrate how to prepare a `rands.dat` file for the DESI BGS sample, for instance.

4. **Grid input:** `Option 2`
   
   If an AMR simulation snapshot is previosly processed and transformed into a uniform grid or if, for instance, the reconstruction of the density and velocity fields from a galaxy survey has been carried out by an external tool on a uniform grid, the user may need to apply **AVISM** directly on this data structure. In this case, the grid input must provide the following information:
   
   * `float32: ZETA` 
   * `float32(1:NX,1:NY,1:NZ): DELTA`
   * `float32(1:NX,1:NY,1:NZ): V_x` (km/s)
   * `float32(1:NX,1:NY,1:NZ): V_y` (km/s)
   * `float32(1:NX,1:NY,1:NZ): V_z` (km/s)

   With `ZETA` the redshift and `DELTA` and `(V_x, V_y, V_z)` the density contrast ($\delta = \rho / \rho_B - 1$) and velocity fields defined on the grid.

   When this type of input is selected, the code expects a `bin_file_gridXXXXX` binary file inside the `path_to_AVISM/input_data` directory. In analogy to the particle input, the user must specify an `iteration` or `snapshot` number `XXXXX` but, if this feature is not needed, one can simply provide **AVISM** with a bin_file_grid00001 and tell the code to find voids just in iteration `1`.

   See the user does not have to specify `(N_x, N_y, N_z)` inside the `bin_file_gridXXXXX` input file. The grid size will be specified inside the `config.dat` configuration file (see below, at **Run configuration**).

   The python scripts `tools/linear2M++_2_avism.py` and `tools/manticore2avism.py` serve as examples to properly prepare a grid input from a full linear reconstruction ([2M++_linear](https://cosmicflows.iap.fr/)) and a non-linear constrained simulation ([Manticore-Local](https://arxiv.org/abs/2505.10682))), respectively, of the Local Universe consisting of a uniform grid with the density and velocity fields defined.

5. **Gadget-like input:** `Option 3`

   A reader for [Arepo](https://arepo-code.org/) cosmological simulations (particularly the [IllustrisTNG](https://www.tng-project.org/) suite) and [FLAMINGO](https://dataweb.cosma.dur.ac.uk:8443/flamingo/index.html) is provided. This way, the user can give as input to the void finder all gas or dark matter particles from a snapshot. Care must be taken, however, as the [HDF5](https://www.hdfgroup.org/) library has to be properly installed and linked inside the Makefile. If this input is chosen, input files should be inside `path_to_AVISM/simu_arepo` or `path_to_AVISM/simu_flamingo`, depending on the chosen option.

   This option must only be used for directly reading data from Gadget-like outputs and, hence, uses raw simulation data, such as dark matter or gas particles, as input. This kind of usage is very different from utilising the TNG readers inside `tools`, which are just examples for handling halo catalogues to prepare a *generic* particle-like (`Option 2`) input.

   **In this case, no treatment on particle positions is required, as AVISM internally transforms them to the (-L/2, L/2) range.**

## Run configuration

**AVISM** runs are highly customizable via `config/voids.dat`, where the user can specify different values for the physical parameters governing the void-finding procedure. Nevertheless, first, the user must introduce the right configuration for the code to run properly:

```
*******************************************************************************
*       General parameters block                                      
*******************************************************************************
files: first, last, every ---------------------------------------------------->
1300,1300,1
cells for the coarser grid --------------------------------------------------->
128,128,128
min and max levels of the hierarchies to be used by voidfind   --------------->
0,0
Hubble constant (h), omega matter -------------------------------------------->
0.678,0.31
comoving box size ------------------------------------------------------------>
147.5
periodic boundary conditions -> 0: no, 1: yes -------------------------------->
1
```

In this first block, the user must specify the iteration range, where `first` is the first iteration to be processed and `last` is the last one, in steps of `every`. Next, if voids-in-voids are required, $\ell_{min}$ and $\ell_{max}$ levels must be introduced, with the grid size $N_x, N_y, N_z$ corresponding to the coarser grid ($\ell_{min}$), gaining a factor of 2 in resolution as we go up in levels. If the user only needs a single void population (without hierarchy), a single level $\ell_{min} = \ell_{max}$ can be introduced, with a proper resolution. Last, $h$, $\Omega_m$ and $L$ are specified, with $L$ the size of the bounding box, and periodic boundary conditions can be activated.

**As stated before, $L$ should be defined such that all particles lie in the `(-L/2, L/2)` range in all `x,y,z` directions**.

```
*******************************************************************************
*       Void finder input parameters                                      
*******************************************************************************
maximum number of voids for dimensioning ------------------------------------->
30000000
density contrast threshold for centers --------------------------------------->
-0.8
density contrast threshold for the edges ------------------------------------->
10.
density gradient threshold --------------------------------------------------->
0.25
velocity divergence threshold ------------------------------------------------>
0.
min void radius (in Mpc) ----------------------------------------------------->
3.
min void radius to look for subvoids (in Mpc) -------------------------------->
3.
```

In this block, the physical thresholds for performing the void-finding algorithm are defined. The default values have been rigorously tested, but the user is free to change them. First, the user must specify a maximum number of voids for dimensioning variables. Then, in descending order and keeping the notation of _Monllor-Berbegal et al. 2025_, we have $\delta_1$, $\delta_2$, $\nabla \delta_{th}$ and $\nabla \cdot \mathbf{v}_\text{th}$. Finally, the minimum effective radius to keep a void and the minimum effective radius to look for the subvoids therein must be specified.

```
*******************************************************************************
*       Type of data to process                                   
*******************************************************************************
type of data -> 0:MASCLET, 1:BinPart, 2:BinGrid, 3:GADGET-like --------------->
1
IF MASCLET or Grid data: NX, NY, NZ (INPUT coarse grid size) ----------------->
128,128,128
IF GADGET-like: files per snapshot, PartType (1:gas, 2:dm), DM mass (Msun) --->
16,2,5.38E10
GADGET-like reader: 0:IllustrisTNG, 1:FLAMINGO ------------------------------->
1
IF SURVEY -> 0:yes, 1:no ----------------------------------------------------->
0
```

Here, the user must specify the input data format as described previously. In the case of using `Option 0` or `2`, the input grid size should be supplied, with the previous $N_x, N_y, N_z$ values in `General parameters block` being ignored. On the other hand, if 'Option 3' is chosen (that is, Gadget-like data), the user must specify the number of files per snapshot, the particle type (`PartType`) used as matter tracer and the dark matter particle mass if `PartType=2`. If the input option is `3` one must choose among the different Gadget-like input options. Finally, if the input is of type `1`, it must be specified whether the data comes from a galaxy survey or not.

```
*******************************************************************************
*       Particle data handling parameters                                   
*******************************************************************************
maximum number of particles to read (DIMENSIONING) --------------------------->
2000000000
particle velocity is available -> 0: no, 1: yes ------------------------------>
1
interpolation scheme for particle velocity field (0:TSC, 1:SPH) -------------->
1
interpolation scheme for particle density field (0:TSC, 1:SPH) --------------->
1
Number of nearest neighbours to use to transform into grid ------------------->
32
```

In this part, the user must specify the particle-handling parameters. First, the maximum number of particles allowed to read should be introduced for the dimensioning of variables. The code allows for different velocity and density interpolations. We recommend, however, the SPH option, as it is well-optimized and tested, yielding better results than the TSC kernel. Here, the user must also specify if the particle velocity field is available and the number $N_\text{ngh}$ of nearest neighbours to use for the SPH interpolation. Depending on the grid size and the amount of particles provided as input, this quantity could be changed accordingly, although $N_\text{ngh} = 32$ is a proper value for a balanced case in which cells and particles are approximately in the same number.

```
*******************************************************************************
*       Output management parameters
*******************************************************************************
whether to write cubes that are merged to form voids -> 0: no, 1: yes --->
0
```

This option tells the code to save a `cubesXXXXX` file for each iteration `XXXXX` with all cubes that were created by the void-finding procedure that are later merged to form the final set of voids.

## Output

**AVISM** provides two main output files: `voidsXXXXX` and `mapXXXXX` (and optionally `cubesXXXXX`) that are saved inside the `output_files` folder (automatically created by the code inside `avism.x` folder). 

### `voidsXXXXX`

`voidsXXXXX` corresponds to the void catalogue and contains information about the run (number of levels used for the grid, coarse grid size, box size, ...), information about each level (number of voids, filling fraction, ...), as well as each void main properties (ID, centre, volume, mass, ...). The structure is as follows:

----------------------------------------------------------------------------------

* $N_\ell$ /  $\ell_{min}$ /  $\ell_{max}$  /  $N_x^0$ /  $N_Y^0$ /  $N_z^0$  /  $L$
  
   - $\ell$ / $N_{cubes}$ / $N_{voids}$ / $N_{\ell-1}$ / FF / $\langle  \rho \rangle$
     
      - ID / $X$ / $Y$ / $Z$ / $X_G$ / $Y_G$ / $Z_G$ / Vol / $R$ / $\overline{\rho}$ / $\epsilon$ / IP / ID($\ell-1$) / $R(\ell-1)$ / Mass
        
        .
        .
        .
        
        (for all voids at this level)

      .
      .
      .
     
      (for all levels)

---------------------------------------------------------------------------------- 


Below, we provide three tables (one for each type of information given in `voidsXXXXX`) describing all variables listed before:

| Run variable  | Description |
| ------------- | ------------- |
| $N_\ell$  |  Number of grid levels |
| $\ell_{min}$ and $\ell_{max}$ | Minimum and maximum grid levels  |
| $N_x^0$, $N_y^0$, $N_z^0$ | Coarse (minimum) grid size in each cartesian direction|
| $L$  | Size (in Mpc) of the box in which the particles or grid are defined |


| Level variable  | Description |
| ------------- | ------------- |
| $\ell$  | Which level  |
| $N_{cubes}$ | Number of cubes found by the first void-finding step  |
| $N_{voids}$ | Final number of voids after merging and post-processing |
| $N_{\ell-1}$  | Number of voids in the previous level (parent voids) |
| FF  | Volume filling fraction of voids at this grid level |
| $\langle  \rho \rangle$ | Mean density used to define the density contrast



| Void property  | Description |
| ------------- | ------------- |
| ID | Void ID, corresponding to the ID of the biggest cube belonging to it |
| $X$, $Y$, $Z$| Void centre coordinates, defined as the maximum divergence point|
| $X_G$, $Y_G$, $Z_G$| Void volume-weighed (geometrical) centre |
| Vol | Void total volume (in $\text{Mpc}^3$) |
| $R$ | Void effective radius (in $\text{Mpc}$)|
| $\overline{\rho}$ | Mean density (in mean volume density units) inside the void |
| $\epsilon$ | Void ellipticity |
| IP | Void inverse porosity |
| ID($\ell-1$) | If applicable, ID of parent void at level $\ell-1$ |
| $R(\ell-1)$ | If applicable, radius of parent void at level $\ell-1$|
| Mass | Mass inside the void (in $M_{\odot}$)|



### `mapXXXXX`

The `mapXXXXX` file contains, for each level, the density and divergence velocity fields defined on the 3D grid used to identify voids, as well as the integer field indicating to which void each cell belongs. The basic structure for this file is as follows:

``` 
int32(1:NX,1:NY,1:NZ): MARCA
float32(1:NX,1:NY,1:NZ): DELTA
float32(1:NX,1:NY,1:NZ): DIVERGENCE

      .
      .
      .
     
 (for all levels, without spacing between blocks)
```
Note `NX,NY,NZ` will vary in factors of 2 with increasing hierarchy level.

Below, we provide a brief description of the fields:

| Field | Description |
| ------------- | ------------- |
| MARCA  | Indicates to which void does a cell belong |
| DELTA | Density contrast field ($\delta$) utilised by the void-finding algorithm at this level |
| DIVERGENCE | Velocity divergence field ($\nabla \cdot \mathbf{v}$) utilised by the void-finding algorithm at this level |

### `cubesXXXXX`

The `cubesXXXXX` file contains all cubes that were created by the void-finding procedure that are later merged to form the final set of voids. The structure of the file is as follows:

----------------------------------------------------------------------------------

* $N_\ell$ /  $\ell_{min}$ /  $\ell_{max}$ 
  
   - $\ell$ / $N_{cubes}$ / $N_{voids}$ 
     
      - ID / UVOID / $I_{min}$ / $I_{max}$ / $J_{min}$ / $J_{max}$ / $K_{min}$ / $K_{max}$ / $X_{min}$ / $X_{max}$ / $Y_{min}$ / $Y_{max}$ / $Z_{min}$ / $Z_{max}$
        
        .
        .
        .
        
        (for all cubes at this level)

      .
      .
      .
     
      (for all levels)

---------------------------------------------------------------------------------- 

While the header variables are the same as in `voidsXXXXX`, below we explain the remaining quantities describing each cube:

| Cube property  | Description |
| ------------- | ------------- |
| ID | Cube ID in order of creation |
| UVOID | ID of cube to which it was merged or -1 if cubes were merged to it (and thus this ID becomes a void) |
| $I_{min}$, $I_{min}$ | Cube extension in x cells |
| $J_{min}$, $J_{min}$ | Cube extension in y cells |
| $K_{min}$, $K_{min}$ | Cube extension in z cells |
| $X_{min}$, $X_{min}$ | Real space extension of cube in x direction |
| $Y_{min}$, $Y_{min}$ | Real space extension of cube in y direction |
| $Z_{min}$, $Z_{min}$ | Real space extension of cube in z direction |

### read_voids.py

Inside `tools` the user can find `read_voids.py`. This reader helps load **AVISM**'s output files (`voids`, `cubes` and `map`) into Python for analysis or further post-processing. The functions inside this tool can further help to understand AVISM output structure:



