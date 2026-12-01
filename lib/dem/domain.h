/************************************************************************
 * MechSys - Open Library for Mechanical Systems                        *
 * Copyright (C) 2009 Sergio Galindo                                    *
 *                                                                      *
 * This program is free software: you can redistribute it and/or modify *
 * it under the terms of the GNU General Public License as published by *
 * the Free Software Foundation, either version 3 of the License, or    *
 * any later version.                                                   *
 *                                                                      *
 * This program is distributed in the hope that it will be useful,      *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of       *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the         *
 * GNU General Public License for more details.                         *
 *                                                                      *
 * You should have received a copy of the GNU General Public License    *
 * along with this program. If not, see <http://www.gnu.org/licenses/>  *
 ************************************************************************/

/** @file dem/domain.h .*/

#ifndef MECHSYS_DEM_DOMAIN_H
#define MECHSYS_DEM_DOMAIN_H

// Std lib
#include <cmath>
#include <stdlib.h> // for M_PI
#include <iostream>
#include <fstream>
#include <set>
#include <string>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <list>
#include <utility>

// Hdf5
#ifdef USE_HDF5
#include <hdf5.h>
#include <hdf5_hl.h>
#endif

// Voro++
//#include "src/voro++.cc"
#include "voro++.hh"

// VTK
#ifdef USE_VTK
//#include <vtkCellType.h>
//#include <vtkPolyhedron.h>
#include <vtkSmartPointer.h>
#include <vtkLine.h>
#include <vtkLineSource.h>
#include <vtkPolyData.h>
#include <vtkVersion.h>
#include <vtkCellArray.h>
#include <vtkDoubleArray.h>
#include <vtkPoints.h>
#include <vtkXMLPolyDataWriter.h>
#include <vtkCellData.h>
#include <vtkPointData.h>
#endif // USE_VTK

// MechSys
#include <mechsys/dem/interacton.h>
#include <mechsys/util/array.h>
#include <mechsys/util/util.h>
#include <mechsys/util/numstreams.h>
#include <mechsys/mesh/mesh.h>
#include <mechsys/util/maps.h>
#include <mechsys/util/stopwatch.h>
#include <mechsys/util/tree.h>
#ifdef USE_CUDA
#include <mechsys/dem/dem.cuh>
#endif



namespace DEM
{

struct MtData;


// ----------------------------------------------------------------
// Domain class with Velocity Verlet integration
// ----------------------------------------------------------------

class Domain
{
public:
    // typedefs
    typedef void (*ptFun_t) (Domain & Dom, void * UserData);

    // Constructor
    Domain(void * UserData=NULL,size_t ContactLaw=0);

    // Destructor
    ~Domain();

    // Particle generation
    void GenSpheres      (int Tag, double L, size_t N, double rho, char const * Type,
                          size_t Randomseed, double fraction, double RminFraction = 1.0);                                        ///< General spheres
    void GenSpheresBox (int Tag, Vec3_t const & X0, Vec3_t const & X1,                                                           ///< Generate spheres within a rectangular box defined by the vectors X0 and X1
                        double R, double rho, char const * Type, size_t Randomseed, double fraction, double RminFraction);
    void GenRice         (int Tag, double L, size_t N, double R, double rho, size_t Randomseed, double fraction);                ///< General rices
    void GenBox          (int InitialTag, Vec3_t & Xmin, Vec3_t & Xmax, double R, double Cf, bool Cohesion=false);               ///< Generate six walls with successive tags. Cf is a coefficient to make walls bigger than specified in order to avoid gaps
    void GenBox          (int InitialTag, double Lx, double Ly, double Lz, double R, double Cf, bool Cohesion=false);            ///< Generate six walls with successive tags. Cf is a coefficient to make walls bigger than specified in order to avoid gaps
    void GenOpenBox      (int InitialTag, double Lx, double Ly, double Lz, double R, double Cf);                                 ///< Generate five walls with successive tags. Cf is a coefficient to make walls bigger than specified in order to avoid gaps
    void GenBoundingBox  (int InitialTag, double R, double Cf,bool Cohesion=false);                                              ///< Generate o bounding box enclosing the previous included particles.
    void GenBoundingPlane(int InitialTag, int GroupTag, double R, double Cf,bool Cohesion=false);                                ///< Same as GenBounding but only generates one pair of planes surrounding particles with a given Tag.
    void GenFromMesh     (Mesh::Generic & M, double R, double rho, bool cohesion=false, bool MC=true, double thickness = 0.0);   ///< Generate particles from a FEM mesh generator
    void AddVoroPack     (int Tag, double R, double Lx, double Ly, double Lz, size_t nx, size_t ny, size_t nz,
    double rho, bool Cohesion, bool Periodic,size_t Randomseed, double fraction, Vec3_t q = OrthoSys::O);                        ///< Generate a Voronoi Packing with dimensions Li and polihedra per side ni
    void AddVoroPack(int Tag, double R, double Lx, double Ly, double Lz, size_t nx, size_t ny, size_t nz,
    double rho, bool Cohesion, bVec3_t Periodic,size_t Randomseed, double fraction, Vec3_t q = OrthoSys::O);                     ///< Generate a Voronoi Packing with dimensions Li and polihedra per side ni, Periodic conditions are chosen for each particle
    // Single particle addition
    void AddSphere   (int Tag, Vec3_t const & X, double R, double rho);                                                          ///< Add sphere
    void AddCube     (int Tag, Vec3_t const & X, double R, double L, double rho, double Angle=0, Vec3_t * Axis=NULL);            ///< Add a cube at position X with spheroradius R, side of length L and density rho
    void AddRecBox   (int Tag, Vec3_t const & X, Vec3_t const & L, double R, double rho, double Angle=0, Vec3_t * Axis=NULL);    ///< Add a rectangular box with dimensions given by the vector L
    void AddTetra    (int Tag, Vec3_t const & X, double R, double L, double rho, double Angle=0, Vec3_t * Axis=NULL);            ///< Add a tetrahedron at position X with spheroradius R, side of length L and density rho
    void AddDrill    (int Tag, Vec3_t const & X, double R, double Lt, double Ll, double rho);                                    ///< A drill made as a combination of a cube and a pyramid.
    void AddRice     (int Tag, Vec3_t const & X, double R, double L, double rho, double Angle=0, Vec3_t * Axis=NULL);            ///< Add a rice at position X with spheroradius R, side of length L and density rho
    void AddPlane    (int Tag, Vec3_t const & X, double R, double Lx,double Ly, double rho, double Angle=0, Vec3_t * Axis=NULL); ///< Add a cube at position X with spheroradius R, side of length L and density rho
    void AddVoroCell (int Tag, voro::voronoicell & VC, double R, double rho, bool Erode, Vec3_t nv = iVec3_t(1.0,1.0,1.0));      ///< Add a single voronoi cell, it should be built before tough
    void AddTorus    (int Tag, Vec3_t const & X, Vec3_t const & N, double Rmax, double R, double rho);                           ///< Add a single torus at position X with a normal N, circunference Rmax and spheroradius R
    void AddCylinder (int Tag, Vec3_t const & X0, double R0, Vec3_t const & X1, double R1, double R, double rho);                ///< Add a cylinder formed by the connection of two circles at positions X0 and X1 and radii R0 and R1
    void AddFromJson (int Tag, char const * Filename, double R, double rho, double scale,bool Erode = false);                    ///< Add a particle generated from Json mesh
    void AddFromOBJ  (int Tag, char const * Filename, double R, double rho, double scale,bool Erode = false);                    ///< Add a particle generated from OBJ  mesh file


    // 
    //void AddParticle (DEM::Particle * Pa);                                                                                       ///< Add a particle as an exact copy of particle Pa

    // Methods
    void SetProps          (Dict & D);                                                                          ///< Set the properties of individual grains by dictionaries
    void Initialize        (double dt=0.0);                                                                     ///< Set the particles to a initial state and asign the possible insteractions
    void SaveRestartState  (hid_t FileID);          ///< Restart datasets written by Save()
    void LoadRestartState  (hid_t FileID);          ///< Restart datasets read by Load()
    void AssignPersistentIds();
    bool CheckpointReady = false;                  ///< One-shot resumed Solve: skip initialization/bootstrap
    bool VVStateReady = false;                     ///< Only completed VV integration boundaries may be saved
    uint64_t NextPersistentId = 1;
    void Solve             (double tf, double dt, double dtOut, ptFun_t ptSetup=NULL, ptFun_t ptReport=NULL,
                            char const * FileKey=NULL, bool Render=true, size_t Nproc=1,double minEkin=0.0);       ///< Run simulation the simulation up to time tf, with dt and dtOut the time and report steps. The funstion Setup and Report are used to control the workflow form outside, filekey is used to name the report files. VOut has the options 0 no visualization, 1 povray, 2 xmdf and 3 both. minEkin is a minimun of kinetic energy before the simulation stops
#ifdef USE_HDF5    
    void WriteBF           (char const * FileKey);                                                              ///< Save a h5 with branch and force information
    void WriteFrac         (char const * FileKey);                                                              ///< Save a xdmf file for fracture visualization
    void WriteXDMF         (char const * FileKey);                                                              ///< Save a xdmf file for visualization
    void Save              (char const * FileKey);                                                              ///< Save the current domain
    void Load              (char const * FileKey);                                                              ///< Load the domain form a file

#endif

    void UpdateLinkedCells ();                                                                                  ///< Update the linked cells
    void BoundingBox       (Vec3_t & minX, Vec3_t & maxX);                                                      ///< Defines the rectangular box that encloses the free particles.
    void BoundingBoxTag    (Vec3_t & minX, Vec3_t & maxX, int Tag);                                             ///< Defines the rectangular box that encloses the particles of a given Tag.
    void BoundingBoxAll    (Vec3_t & minX, Vec3_t & maxX);                                                      ///< Defines the rectangular box that encloses all the particles particles.
    void Center            (Vec3_t C = Vec3_t(0.0,0.0,0.0));                                                    ///< Centers the domain around C
    void ClearInteractons  ();                                                                                  ///< Reset the interactons
    void ResetInteractons  ();                                                                                  ///< Reset the interactons
    void ResetDisplacements();                                                                                  ///< Reset the displacements
    double MaxDisplacement ();                                                                                  ///< Calculate maximun displacement
    double MaxDim          ();                                                                                  ///< Calculate maximun size of free particles
    void ResetContacts     ();                                                                                  ///< Reset the contact list
    void SetEnergyBalance (bool yes);      ///< Point the contact kernels at the energy-balance variants (yes) or the baseline ones (no)
    void SetSphereCoulombMode (size_t mode); ///< Sphere Coulomb friction model: 0 legacy, 1 LAMMPS, 2 PFC, 3 Yade (2 and 3 run on the CPU path only)
    bool EmitEnergyBalance (void) const;   ///< Should the energy-balance contact datasets/attributes be written?
    void UpdateContacts    ();                                                                                  ///< Update all the contact lists
    void EnergyOutput      (size_t IdxOut, std::ostream & OutFile);                                             ///< Output of the energy variables
    void GetGSD            (Array<double> & X, Array<double> & Y, Array<double> & D, size_t NDiv=10) const;     ///< Get the Grain Size Distribution
    void Clusters          ();                                                                                  ///< Check the bounded particles in the domain and how many connected clusters are still present
    void DelParticles      (Array<int> const & Tags);                                                           ///< Delete particle
    void DelParticlesIdx   (Array<int> const & idxs);                                                           ///< Delete particle by index

    // Access methods
    Particle       * GetParticle  (int Tag, bool Check=true);       ///< Find first particle with Tag. Check => check if there are more than one particle with tag=Tag
    Particle const & GetParticle  (int Tag, bool Check=true) const; ///< Find first particle with Tag. Check => check if there are more than one particle with tag=Tag
    void             GetParticles (int Tag, Array<Particle*> & P);  ///< Find all particles with Tag

    // Auxiliar methods
    void   LinearMomentum  (Vec3_t & L);                    ///< Return total momentum of the system
    void   AngularMomentum (Vec3_t & L);                    ///< Return total angular momentum of the system
    double CalcEnergy      (double & Ekin, double & Epot);  ///< Return total energy of the system
    double CriticalDt      ();                              ///< Calculate critical time step from existing particles


#ifdef USE_OMP
    omp_lock_t                                        lck;                         ///< to protect variables in multithreading
#endif
    Array<std::pair<size_t, size_t> >                 ListPosPairs;                ///< List of all possible particles pairs
    iVec3_t                                           LCellDim;                    ///< Dimensions of the linked cell array
    Array<Array <size_t> >                            LinkedCell;                  ///< Linked Cell array for optimization.
    Vec3_t                                            LCxmin;                      ///< Bounding box low   limit for the linked cell array
    Vec3_t                                            LCxmax;                      ///< Bounding box upper limit for the linked cell array
    Vec3_t                                            DxLC;                        ///< box sizes of the linked cells in each dimension
    std::map<std::pair<int,int>, double>              FricCoeff;                   ///< Friction coefficient map defined by user

    // Data
    bool                                              Initialized;                 ///< System (particles and interactons) initialized ?
    bool                                              RotPar;                      ///< Check if particles should be rotated, useful if particle displacements are small
    bool                                              Finished;                    ///< Has the simulation finished
    bool                                              Dilate;                      ///< True if eroded particles should be dilated for visualization
    bool                                              UseVelocityVerlet;       // use the updated velocity verlet method or the previous position verlet + leapfrog?
    Array<size_t>                                     FreePar;                     ///< Particles that are free
    Array<size_t>                                     NoFreePar;                   ///< Particles that are not free
    Array<Particle*>                                  Particles;                   ///< All particles in domain
    Array<Interacton*>                                Interactons;                 ///< All interactons
    Array<BInteracton*>                               BInteractons;                ///< Cohesion interactons
    double                                            Time;                        ///< Current time
    double                                            Dt;                          ///< Time step
    double                                            Evis;                        ///< Energy dissipated by the viscosity of the grains
    double                                            Efric;                       ///< Energy dissipated by friction
    double                                            Wext;                        ///< Work done by external forces
    double                                            Vs;                          ///< Volume occupied by the grains
    double                                            Ms;                          ///< Total mass of the particles
    double                                            Alpha;                       ///< Verlet distance
    double                                            Beta;                        ///< Binmultiplier
    double                                            Xmax;                        ///< Maximun distance along the X axis (Periodic Boundary)
    double                                            Xmin;                        ///< Minimun distance along the X axis (Periodic Boundary)
    double                                            Ymax;                        ///< Maximun distance along the Y axis (Periodic Boundary)
    double                                            Ymin;                        ///< Minimun distance along the Y axis (Periodic Boundary)
    double                                            Zmax;                        ///< Maximun distance along the Z axis (Periodic Boundary)
    double                                            Zmin;                        ///< Minimun distance along the Z axis (Periodic Boundary)
    double                                            ThermostatInteractionRange;  ///< Optional extra candidate range for custom contact-force kernels
    Vec3_t                                            Per;                         ///< Periodic distance vector
    double                                            MaxDmax;                     ///< Maximun value for the radious of the spheres surronding each particle
    void *                                            UserData;                    ///< Some user data
    String                                            FileKey;                     ///< File Key for output files
    size_t                                            Nproc;                       ///< Number of cores for multithreading
    size_t                                            idx_out;                     ///< Index of output
    size_t                                            iter;                        ///< Iteration counter
    size_t                                            NumUp;                       ///< Contact-list rebuilds during the last Solve
    size_t                                            IterUp;                      ///< Iterations accumulated between those rebuilds
    size_t                                            IterUpBase;                  ///< Iteration of the last rebuild
    size_t                                            ContactLaw;                  ///< Contact law index
    size_t                                            SphereCoulombMode;           ///< Sphere Coulomb mode: 0 legacy elastic cap with dashpot; 1 LAMMPS total-force cap; 2 PFC elastic cap with dashpot off while sliding; 3 Yade total normal limit with elastic tangential cap
    bool                                              SphereTensileCutoff;         ///< Clamp tensile total normal force for sphere contacts
    bool                                              SphereFirstContactCorrection;///< Scale the first active tangential history increment by contact activation fraction
    bool                                              SphereCoulombModeCpuOnlyWarned; ///< Warn once when a CPU-only Coulomb mode is clamped on the device
    bool                                              EnergyBalance;               ///< Point the contact kernels at the energy-balance variants (default false: the baseline kernels run and nothing extra is recorded)
    std::unordered_map<size_t,CInteracton *>          PairtoCInt;                  ///< A map to identify which interacton has a given pair
    Array<Array <int> >                               Listofclusters;              ///< List of particles belonging to bounded clusters (applies only for cohesion simulations)
    MtData *                                          MTD;                         ///< Multithread data

    // Some utilities when the interactions are mainly between spheres
    bool                                              MostlySpheres;               ///< If the simulation is mainly between spheres this should be true
    FrictionMap_t                                     FricSpheres;                 ///< The friction value for spheres only
    std::unordered_map<size_t,double>                 PrevSphereDelta;             ///< Previous signed overlap for sphere first-contact correction
    FrictionMap_t                                     RollSpheres;                 ///< Map storing the rolling resistance between spheres
    void     CalcForceSphere(double dt=-1.0);                                                    ///< Calculate force between only spheres spheres
    
    // --- VELOCITY VERLET: additional state vectors ---
    Array<Vec3_t>                                     A;      // translational accelerations
    Array<Vec3_t>                                     Wdot;  // body‑frame angular accelerations


    //CUDA Implementation
#ifdef USE_CUDA
    size_t Nthread = 256;                                                   ///< Number of GPU threads 
    void UpLoadDevice(size_t Nc=1, bool first = true, bool updatestate = true);                      ///< Upload the domain to cuda device
    void DnLoadDevice(size_t Nc=1, bool force = true);                      ///< Download the key data from device
    void SetVelocityDevice (size_t idx, double vx, double vy, double vz);   ///< Set one particle's velocity on the device (prescribed motion)
    void UpdateContactsDevice();                                            ///< Update contacts lists in device
    void UpdateContactsDevicePreForce();                                    ///< Pre-force rebuild preserving the velocity-Verlet integration state
    thrust::device_vector<ParticleCU>      bParticlesCU;                    ///< device vector of particles
    thrust::device_vector<DynParticleCU>   bDynParticlesCU;                 ///< device vector of particles
    thrust::device_vector<real>            bMaxDCU;                         ///< device vector of maximun displacements
    thrust::device_vector<real3>           bVertsCU;                        ///< device vector of particle vertices
    thrust::device_vector<real3>           bVertsoCU;                       ///< device vector of particle vertices original positions
    thrust::device_vector<size_t>          bEdgesCU;                        ///< device vector of edges indexes to vertices
    thrust::device_vector<size_t>          bFacidCU;                        ///< device vector of ordered vertex indexes belonging to a face
    thrust::device_vector<size_t>          bFacesCU;                        ///< device vector of faces indexes to vertices
    thrust::device_vector<InteractonCU>    bInteractons;                    ///< Arrays of possible interaction pairs
    thrust::device_vector<ComInteractonCU> bComInteractons;                 
    thrust::device_vector<DynInteractonCU> bDynInteractonsVV;
    thrust::device_vector<DynInteractonCU> bDynInteractonsEE;
    thrust::device_vector<DynInteractonCU> bDynInteractonsVF;
    thrust::device_vector<DynInteractonCU> bDynInteractonsFV;
    dem_aux                                demaux;                          ///< structure with auxiliary data
    // Pointers to the GPU arrays
    ParticleCU       * pParticlesCU;                                         
    DynParticleCU    * pDynParticlesCU;                                         
    real             * pMaxDCU;                                             
    real3            * pVertsCU;                                             
    real3            * pVertsoCU;                                             
    size_t           * pEdgesCU;                                             
    size_t           * pFacidCU;                                             
    size_t           * pFacesCU;                                             
    InteractonCU     * pInteractons;                  
    ComInteractonCU  * pComInteractons;                  
    DynInteractonCU  * pDynInteractonsVV;
    DynInteractonCU  * pDynInteractonsEE;
    DynInteractonCU  * pDynInteractonsVF;
    DynInteractonCU  * pDynInteractonsFV;
    dem_aux          * pdemaux = NULL;
    // Pointers to the main function calculating forces and dynamics
    ForceVV_ptr_t      pForceVV;                                            ///< pointer to the force calculation for vertex vertex
    ForceEE_ptr_t      pForceEE;                                            ///< pointer to the force calculation for edge edge (default: optimised kernel)
    ForceVF_ptr_t      pForceVF;                                            ///< pointer to the force calculation for vertex face
    ForceFV_ptr_t      pForceFV;                                            ///< pointer to the force calculation for face vertex
    Translate_ptr_t    pTranslate;                                          ///< pointer to the translation function
    Rotate_ptr_t       pRotate;                                             ///< pointer to the rotation function
    Move_ptr_t         pMove;                                               ///< pointer to the combined translation/rotation function (NULL: use pTranslate and pRotate)
    Reset_ptr_t        pReset;                                              ///< pointer to the reset function
    void             * pExtraParams;                                        ///< pointer to a structure of extra parameters for force calculation


    // additional devices and pointers for verlet integration on the gpu
    thrust::device_vector<real3> bA;            ///< device translational accelerations
    real3 * pA;                                 ///< pointer to bA
    VerletStep1_ptr_t      pVerletStep1;
    FinalizeVelocity_ptr_t pFinalizeVelocity;

    thrust::device_vector<real3> bWdot;    // device angular accelerations
    real3                     * pWdot;
    OrientationUpdate_ptr_t     pOrientationUpdate;
    FinalizeRotation_ptr_t      pFinalizeRotation;
    EnforceAngularFixity_ptr_t  pEnforceAngularFixity;
    RecomputeAccelerations_ptr_t pRecomputeAccelerations;
#endif

    // One iteration is split into three stages, chosen once at the top of Solve from
    // UseVelocityVerlet, so no time loop tests the integrator. The middle stage is the
    // force pass, which both solvers evaluate in the same place: a coupled solver can
    // therefore insert its own work (the LBM imprint, for instance) between the DEM
    // forces and the move, for either integrator. Position Verlet has no pre-force
    // stage; velocity Verlet has pre (half kick, drift, list check) and post (velocity
    // finalisation) around the same force pass.
    void               SelectStages (void);                                 ///< choose the three stages from UseVelocityVerlet
    void               InitVerletAccelerations (void);                      ///< size A/Wdot and evaluate them from the initial forces
    void (Domain::*pPreForce ) (void);                                      ///< pre-force stage (NULL for position Verlet)
    void (Domain::*pCalcForce) (void);                                      ///< force pass
    void (Domain::*pPostForce) (void);                                      ///< post-force stage
    void               PreForceVV  (void);                                  ///< velocity Verlet: half kick, drift, list validity
    void               PostForceVV (void);                                  ///< velocity Verlet: finalise translational and angular velocities
    void               PostForcePV (void);                                  ///< position Verlet: move and list validity
    void               CalcForces  (void);                                  ///< CUDA force pass, shared by both integrators
    void               CalcForcesVV (void);                                 ///< CPU force pass with the half-step velocities
    void               CalcForcesPV (void);                                 ///< CPU force pass with the per-thread accumulators

};

/////////////////////////////////////////////////////////////////////////////////////////// Implementation /////

struct MtData   /// A structure for the multi-thread data
{
    size_t                        ProcRank; ///< Rank of the thread
    size_t                          N_Proc; ///< Total number of threads
    DEM::Domain *                      Dom; ///< Pointer to the lbm domain
    double                             Dmx; ///< Maximun displacement
    Array<std::pair<size_t,size_t> >    LC; ///< A temporal list of new contacts
    Array<std::pair<size_t,size_t> >   LCE; ///< A temporal list of contacts to erase
    Array<CInteracton * >              LCI; ///< A temporal array of posible Cinteractions
    Array<size_t>                      LCB; ///< A temporal array of posible Binteractions
    Array<std::pair<size_t,size_t> >  CLCI; ///< An array of confirmed pairs
    Array<std::pair<iVec3_t,size_t> >  LLC; ///< A temporal array of possible linked cells locations
    Array<std::pair<size_t,size_t> >   LPP; ///< A temporal array of possible particle types
    Array<Vec3_t>                       F; ///< Per-thread accumulated forces
    Array<Vec3_t>                       T; ///< Per-thread accumulated torques
};

// Constructor & Destructor

inline Domain::Domain (void * UD, size_t contactlaw)
{
    Initialized = false;
    Dilate = false;
    RotPar = true;
    UseVelocityVerlet = false;
    Time = 0.0;
    iter = 0;
    NumUp = 0;
    IterUp = 0;
    IterUpBase = 0;
    Alpha = 0.05;
    Beta  = 2.0;
    UserData = UD;
    MostlySpheres = false;
    Xmax = Xmin = Ymax = Ymin = Zmax = Zmin =0.0;
    ThermostatInteractionRange = 0.0;
    ContactLaw = contactlaw;
    SphereCoulombMode = 0;
    SphereTensileCutoff = false;
    SphereFirstContactCorrection = false;
    SphereCoulombModeCpuOnlyWarned = false;
    EnergyBalance = false;
    pPreForce  = NULL;
    pCalcForce = NULL;
    pPostForce = NULL;
#ifdef USE_OMP
    omp_init_lock(&lck);
#endif
#ifdef USE_CUDA
    if (contactlaw==0) pForceVV   = CalcForceVV;
    if (contactlaw==1) pForceVV   = CalcForceVV_Hertz;
    pForceEE   = CalcForceEEPre;
    pForceVF   = CalcForceVFPre;
    pForceFV   = CalcForceFVPre;
    pTranslate = Translate;
    pRotate    = Rotate;
    pMove      = MoveParticles;
    pReset     = Reset;

    pVerletStep1 = VerletStep1;
    pFinalizeVelocity = FinalizeVelocity;
    pOrientationUpdate = OrientationUpdate;
    pFinalizeRotation  = FinalizeRotation;
    pExtraParams = NULL;
    pEnforceAngularFixity = EnforceAngularFixity;
    pRecomputeAccelerations = RecomputeAccelerations;
#endif
}


inline void Domain::SetEnergyBalance (bool yes)
{
    // The baseline kernels are the default. Selecting the energy-balance variants
    // (used only when the extra contact output is actually wanted) installs
    // kernels that also accumulate Fndpot/Ftdpot/Epot/dEvis/dEfric/Nc/NormalOverlap.
    EnergyBalance = yes;
#ifdef USE_CUDA
    if (ContactLaw==0)
    {
        pForceVV = yes ? CalcForceVV_EnergyBalance : CalcForceVV;
    }
    if (ContactLaw==1)
    {
        pForceVV = yes ? CalcForceVV_Hertz_EnergyBalance : CalcForceVV_Hertz;
    }
    pForceEE = yes ? CalcForceEEPre_EnergyBalance : CalcForceEEPre;
    pForceVF = yes ? CalcForceVFPre_EnergyBalance : CalcForceVFPre;
    pForceFV = yes ? CalcForceFVPre_EnergyBalance : CalcForceFVPre;
    pReset   = yes ? Reset_EnergyBalance          : Reset;
#else
    (void)yes; // no CUDA kernels to select; the flag only affects output on the CPU path
#endif
}

inline void Domain::SetSphereCoulombMode (size_t mode)
{
    // 0 legacy elastic cap with dashpot, 1 LAMMPS total-force cap, 2 PFC elastic cap
    // with the dashpot off while sliding, 3 Yade total normal limit with an elastic
    // tangential cap.  The CUDA kernels implement 0 and 1 and warn once when a
    // CPU-only mode is clamped; selecting a mode again re-arms that warning.
    if (mode>3)
        throw new Fatal("SphereCoulombMode must be 0 (legacy), 1 (LAMMPS), 2 (PFC) or 3 (Yade), got %zd",mode);
    SphereCoulombMode = mode;
    SphereCoulombModeCpuOnlyWarned = false;
}

inline char const * SphereCoulombModeName (size_t mode)
{
    switch (mode)
    {
        case 0: return "legacy elastic cap with dashpot";
        case 1: return "LAMMPS total-force cap";
        case 2: return "PFC elastic cap, dashpot off while sliding";
        case 3: return "Yade total normal limit, elastic tangential cap";
    }
    return "unknown";
}

inline bool Domain::EmitEnergyBalance (void) const
{
#ifdef USE_CUDA
    return EnergyBalance;
#else
    return true; // the CPU contact force path always fills the energy-balance fields
#endif
}

inline Domain::~Domain ()
{
    //for (size_t i=0; i<Particles.Size();   ++i) if (Particles  [i]!=NULL) delete Particles  [i];
    //for (size_t i=0; i<CInteractons.Size(); ++i) if (CInteractons[i]!=NULL) delete CInteractons[i];
    //for (size_t i=0; i<BInteractons.Size(); ++i) if (BInteractons[i]!=NULL) delete BInteractons[i];
}

//All the methods for particle generation

#include<mechsys/dem/dompargen.h>

// Methods

inline void Domain::SetProps (Dict & D)
{
    for (size_t i =0 ; i<Particles.Size(); i++)
    {
        for (size_t j=0; j<D.Keys.Size(); ++j)
        {
            int tag = D.Keys[j];
            if (tag==Particles[i]->Tag)
            {
                SDPair const & p = D(tag);
                if (p.HasKey("Gn"))
                {
                    Particles[i]->Props.Gn = p("Gn");
                }
                if (p.HasKey("Gt"))
                {
                    Particles[i]->Props.Gt = p("Gt");
                }
                if (p.HasKey("Gv"))
                {
                    Particles[i]->Props.Gv = p("Gv");
                }
                if (p.HasKey("Gm"))
                {
                    Particles[i]->Props.Gm = p("Gm");
                }
                if (p.HasKey("Kn"))
                {
                    Particles[i]->Props.Kn = p("Kn");
                }
                if (p.HasKey("Kt"))
                {
                    Particles[i]->Props.Kt = p("Kt");
                }
                if (p.HasKey("Bn"))
                {
                    Particles[i]->Props.Bn = p("Bn");
                }
                if (p.HasKey("Bt"))
                {
                    Particles[i]->Props.Bt = p("Bt");
                }
                if (p.HasKey("Bm"))
                {
                    Particles[i]->Props.Bm = p("Bm");
                }
                if (p.HasKey("Mu"))
                {
                    Particles[i]->Props.Mu = p("Mu");
                }
                if (p.HasKey("Eps"))
                {
                    Particles[i]->Props.eps = p("Eps");
                }
                if (p.HasKey("Beta"))
                {
                    Particles[i]->Props.Beta = p("Beta");
                }
                if (p.HasKey("Eta"))
                {
                    Particles[i]->Props.Eta = p("Eta");
                }
            }
        }
    }
    for (size_t i=0; i<BInteractons.Size(); i++)
    {
        BInteractons[i]->UpdateParameters();
    }
    for (auto it=PairtoCInt.begin();it!=PairtoCInt.end();++it)
    {
        it->second->UpdateParameters(ContactLaw);
    }
}


inline void Domain::Initialize (double dt)
{
    if (!Initialized)
    {
        // initialize all particles
        for (size_t i=0; i<Particles.Size(); i++)
        {
            Particles[i]->Initialize(i);
            Particles[i]->InitializeVelocity(dt);
        }
        //Initializing the energies
        Evis = 0.0;
        Efric = 0.0;
        Wext = 0.0;

        // initialize
        //ResetInteractons();
        // info
        Util::Stopwatch stopwatch;
        printf("\n%s--- Initializing particles ------------------------------------------------------%s\n",TERM_CLR1,TERM_RST);
        // set flag
        Initialized = true;

        // info
        double Ekin, Epot, Etot;
        Etot = CalcEnergy (Ekin, Epot);
        printf("%s  Kinematic energy   = %g%s\n",TERM_CLR4, Ekin, TERM_RST);
        printf("%s  Potential energy   = %g%s\n",TERM_CLR4, Epot, TERM_RST);
        printf("%s  Total energy       = %g%s\n",TERM_CLR2, Etot, TERM_RST);
    }
    else
    {
        for (size_t i=0; i<Particles.Size(); i++)
        {
            if (Particles[i]->vxf) Particles[i]->xb(0) = Particles[i]->x(0) - Particles[i]->v(0)*dt;
            if (Particles[i]->vyf) Particles[i]->xb(1) = Particles[i]->x(1) - Particles[i]->v(1)*dt;
            if (Particles[i]->vzf) Particles[i]->xb(2) = Particles[i]->x(2) - Particles[i]->v(2)*dt;
        }
    }

}

inline void Domain::Solve (double tf, double dt, double dtOut, ptFun_t ptSetup, ptFun_t ptReport, char const * TheFileKey, bool Render, size_t TheNproc, double minEkin)
{
    bool const resume_checkpoint = CheckpointReady;
    if (resume_checkpoint && (!UseVelocityVerlet || dt!=Dt))
        throw new Fatal("VV checkpoint continuation requires unchanged timestep and VV integration");
    // Chosen once, here: the time loop below never tests UseVelocityVerlet.
    SelectStages();

    VVStateReady = false;
    // Assigning some domain particles especifically to the output
    if (TheFileKey != NULL) FileKey.Printf("%s",TheFileKey);
    else                    FileKey.Printf("");
    idx_out = 0;
    
    //Assigning the value for the time step to the domain variable
    Dt = dt;
    Nproc = TheNproc;

    // initialize particles
    if (!resume_checkpoint) Initialize (Dt);
    AssignPersistentIds();


    // calc the total volume of particles (solids)
    FreePar.Resize(0);
    NoFreePar.Resize(0);
    Vs = 0.0;
    Ms = 0.0;
    MaxDmax        =  0.0;
    double MaxKn   =  0.0;
    double MaxBn   =  0.0;
    double MinDmax = -1.0;
    double MinMass = -1.0;

    for (size_t i=0; i<Particles.Size(); i++) 
    { 
        if (Particles[i]->IsFree())
        {
            Vs += Particles[i]->Props.V;
            Ms += Particles[i]->Props.m;
            if (Particles[i]->Dmax     > MaxDmax) MaxDmax = Particles[i]->Dmax;
            if (Particles[i]->Props.Kn > MaxKn  ) MaxKn   = Particles[i]->Props.Kn;
            if (Particles[i]->Dmax     < MinDmax||(MinDmax<0.0)) MinDmax = Particles[i]->Dmax;
            if (ContactLaw==0)
            {
                if (Particles[i]->Props.m  < MinMass||(MinMass<0.0)) MinMass = Particles[i]->Props.m;
            }
            else if (ContactLaw==1)
            {
                if (Particles[i]->Props.m  < MinMass||(MinMass<0.0)) MinMass = Particles[i]->Props.m/Particles[i]->Dmax;
            }
            FreePar.Push(i);
        }
        else NoFreePar.Push(i);
        Particles[i]->Index = i;
    }
    for (size_t i=0; i<BInteractons.Size(); i++)
    {
        double pbn = std::max(BInteractons[i]->Bn/BInteractons[i]->L0,BInteractons[i]->Bt/BInteractons[i]->L0);
        if (pbn > MaxBn) MaxBn = pbn;
    }


    // info
    Util::Stopwatch stopwatch;
    printf("\n%s--- Solving ---------------------------------------------------------------------%s\n",TERM_CLR1,TERM_RST);
    printf("%s  Total mass   of free particles            =  %g%s\n"        ,TERM_CLR4, Ms                                   , TERM_RST);
    printf("%s  Total volume of free particles            =  %g%s\n"        ,TERM_CLR4, Vs                                   , TERM_RST);
    printf("%s  Total number of particles                 =  %zd%s\n"       ,TERM_CLR2, Particles.Size()                     , TERM_RST);
    printf("%s  Time step                                 =  %g%s\n"        ,TERM_CLR2, dt                                   , TERM_RST);
    printf("%s  Simulated Time                            =  %g%s\n"        ,TERM_CLR2, tf                                   , TERM_RST);
    printf("%s  Verlet distance                           =  %g%s\n"        ,TERM_CLR2, Alpha                                , TERM_RST);
    printf("%s  Velocity Verlet integrator                =  %s%s\n"        ,TERM_CLR2, UseVelocityVerlet?"on":"off"                , TERM_RST);
    printf("%s  Energy balance tracking                   =  %s%s\n"        ,TERM_CLR2, EnergyBalance?"on":"off"                    , TERM_RST);
    printf("%s  Coulomb friction model                    =  %zd (%s)%s\n" ,TERM_CLR2, SphereCoulombMode, SphereCoulombModeName(SphereCoulombMode), TERM_RST);
    printf("%s  Suggested Time Step                       =  %g%s\n"        ,TERM_CLR5, 0.1*sqrt(MinMass/(MaxKn+MaxBn))      , TERM_RST);
    if (Xmax-Xmin>1.0e-12)
    printf("%s  Periodic Boundary conditions in X between =  %g and %g%s\n" ,TERM_CLR5, Xmin, Xmax                           , TERM_RST);
    if (Ymax-Ymin>1.0e-12)
    printf("%s  Periodic Boundary conditions in Y between =  %g and %g%s\n" ,TERM_CLR5, Ymin, Ymax                           , TERM_RST);
    if (Zmax-Zmin>1.0e-12)
    printf("%s  Periodic Boundary conditions in Z between =  %g and %g%s\n" ,TERM_CLR5, Zmin, Zmax                           , TERM_RST);


    if (Alpha > 2.0*Beta*MaxDmax)
    {
        //Alpha = 2.0*Beta*MaxDmax;
        //printf("%s  Verlet distance changed to                =  %g%s\n"   ,TERM_CLR2, Alpha                                    , TERM_RST);
        Beta = 0.5*Alpha/MaxDmax;
        printf("%s  Beta factor changed to                    =  %g%s\n"   ,TERM_CLR2, Beta                                    , TERM_RST);
    }
    fflush(stdout); 

    // solve
    double t0   = Time;     // initial time
    double tout = t0; // time position for output

    Finished = false;

    Per = Vec3_t(Xmax-Xmin,Ymax-Ymin,Zmax-Zmin);

    // string to output energy data, if user gives the FileKey
    std::ostringstream oss_energy; 
    EnergyOutput (idx_out, oss_energy);

    MTD = new DEM::MtData[Nproc];
    for (size_t i=0;i<Nproc;i++)
    {
        MTD[i].N_Proc   = Nproc;
        MTD[i].ProcRank = i;
        MTD[i].Dom      = this;
        MTD[i].Dmx      = 0.0;
        MTD[i].F.Resize(Particles.Size());
        MTD[i].T.Resize(Particles.Size());
    }
    
    if (!resume_checkpoint) UpdateContacts();


    IterUpBase = iter;
    IterUp     = 0;
    NumUp      = 0;



/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// VELOCITY VERLET: allocate the acceleration arrays
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    if (!resume_checkpoint)
    {
        if (UseVelocityVerlet)
        {
            InitVerletAccelerations();
        }
        else
        {
            A.Resize(Particles.Size());
            Wdot.Resize(Particles.Size());
            for (size_t i=0;i<Particles.Size();i++)
            {
                A[i] = Wdot[i] = OrthoSys::O;
            }
        }
    }
    bool px = (Xmax - Xmin) > Alpha;
    bool py = (Ymax - Ymin) > Alpha;
    bool pz = (Zmax - Zmin) > Alpha;


#ifdef USE_CUDA

    //if (iter==0) UpLoadDevice(Nproc,true);
    //else         UpLoadDevice(Nproc,false);
    // UpLoadDevice seeds the sphere Ft/Fr/PrevDelta/InContact and the feature maps
    // straight from the CPU contact objects, which is what Load() restores, so a resumed run needs no separate device-history dump.
    UpLoadDevice(Nproc,true,true);
    cudaDeviceProp prop;
    cudaGetDeviceProperties (&prop,0);
    std::cout 
        << TERM_CLR2 
        << "  Using GPU:                                =  " << prop.name       << TERM_RST << std::endl
        << "  Using Number of CUDA threads:             =  " << Nthread         << TERM_RST << std::endl
        << "  Number of vertices                        =  " << demaux.nverts   << TERM_RST << std::endl
        << "  Number of edges                           =  " << demaux.nedges/2 << TERM_RST << std::endl
        << "  Number of faces                           =  " << demaux.nfaces/2 << TERM_RST << std::endl;
#endif

    CheckpointReady = false;
    VVStateReady = UseVelocityVerlet;
    // run
    while (Time<tf)
    {

        // output
        if (ptSetup!=NULL) (*ptSetup) ((*this), UserData);
#ifndef USE_CUDA
        if (ptSetup!=NULL)
        {
            // A setup callback is allowed to change orientations/angular
            // velocities; keep the particle-level caches coherent before the
            // force loop reads them.
            #pragma omp parallel for schedule(static) num_threads(Nproc)
            for (size_t i=0; i<Particles.Size(); ++i)
            {
                Particles[i]->UpdateRotCacheIfChanged();
            }
        }
#endif
        if (Time>=tout)
        {
#ifdef USE_CUDA
            DnLoadDevice(Nproc,true);
#endif
            double Ekin,Epot;
            CalcEnergy(Ekin,Epot);
            if (Ekin<minEkin&&Time>0.1*tf)
            {
                printf("\n%s--- Minimun energy reached ---------------------------------------------------------------------%s\n",TERM_CLR1,TERM_RST);
                break;
            }
            if (ptReport!=NULL) (*ptReport) ((*this), UserData);
            if (TheFileKey!=NULL)
            {
                String fn,fb;
                fn.Printf    ("%s_%04d", TheFileKey, idx_out);
                fb.Printf    ("%s_bf_%04d", TheFileKey, idx_out);
                WriteXDMF    (fn.CStr());
                WriteBF      (fb.CStr());
                //EnergyOutput (idx_out, oss_energy);
            }
            //if (BInteractons.Size()>3) Clusters();
            idx_out++;
            tout += dtOut;
        }
        VVStateReady = false;
#ifdef USE_CUDA
        pReset<<<(demaux.nparts+demaux.ncoint)/Nthread+1, Nthread>>>(pParticlesCU, pDynParticlesCU, pInteractons, pComInteractons, pdemaux, pExtraParams);
#endif
        // The three stages selected at the top of Solve. Position Verlet has no
        // pre-force stage; velocity Verlet has both around the shared force pass.
        if (pPreForce != NULL)
        {
            (this->*pPreForce)();
        }
        (this->*pCalcForce)();
        (this->*pPostForce)();
        Time += Dt;
        iter++;
#ifdef USE_CUDA
        demaux.iter = iter;
        demaux.Time = Time;
        SetClock<<<1,1>>>(pdemaux,demaux.iter,demaux.Time);
#endif
        VVStateReady = UseVelocityVerlet;
    }

    // last output
    Finished = true;
#ifdef USE_CUDA
    DnLoadDevice(Nproc,true);
#endif
    if (ptReport!=NULL) (*ptReport) ((*this), UserData);

    // save energy data
    //if (TheFileKey!=NULL)
    //{
        //String fn;
        //fn.Printf("%s_energy.res",TheFileKey);
        //std::ofstream fe(fn.CStr());
        //fe << oss_energy.str();
        //fe.close();
    //}

    // info
    double Ekin, Epot, Etot;
    Etot = CalcEnergy (Ekin, Epot);
    printf("%s  Total number of iterations                                = %zd%s\n",TERM_CLR4,iter, TERM_RST);
    if (NumUp>0)
    {
        printf("%s  Average number of iterations between contact list updates = %zd%s\n",TERM_CLR4,IterUp/NumUp, TERM_RST);
    }
    printf("%s  Kinematic energy                                          = %g%s\n",TERM_CLR4, Ekin, TERM_RST);
    printf("%s  Potential energy                                          = %g%s\n",TERM_CLR4, Epot, TERM_RST);
    printf("%s  Total energy                                              = %g%s\n",TERM_CLR2, Etot, TERM_RST);
}
inline void Domain::InitVerletAccelerations (void)
{
    // Velocity Verlet's first half kick needs a(t) and wdot(t), so the accelerations are
    // evaluated once from the forces at the initial state. Domain::Solve does this itself;
    // a solver that drives the stages on its own (the coupled one) calls this instead.
    A.Resize(Particles.Size());
    Wdot.Resize(Particles.Size());
    for (size_t i=0;i<Particles.Size();i++)
    {
        A[i] = Wdot[i] = OrthoSys::O;
    }

    // Initial forces
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Particles.Size(); i++)
    {
        Particles[i]->F = Particles[i]->Ff;
        Particles[i]->T = Particles[i]->Tf;
    }
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Interactons.Size(); i++)
    {
        Interactons[i]->CalcForce(0.0, Per, iter, ContactLaw, SphereCoulombMode, SphereTensileCutoff, SphereFirstContactCorrection);
        omp_set_lock  (&Interactons[i]->P1->lck);
        Interactons[i]->P1->F += Interactons[i]->F1;
        Interactons[i]->P1->T += Interactons[i]->T1;
        omp_unset_lock(&Interactons[i]->P1->lck);
        omp_set_lock  (&Interactons[i]->P2->lck);
        Interactons[i]->P2->F += Interactons[i]->F2;
        Interactons[i]->P2->T += Interactons[i]->T2;
        omp_unset_lock(&Interactons[i]->P2->lck);
    }
    if (MostlySpheres && ContactLaw==0)
    {
        CalcForceSphere(0.0);
    }

    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Particles.Size(); i++)
    {
        Vec3_t Ft = Particles[i]->F;
        if (Particles[i]->vxf)
        {
            Ft(0) = 0.0;
        }
        if (Particles[i]->vyf)
        {
            Ft(1) = 0.0;
        }
        if (Particles[i]->vzf)
        {
            Ft(2) = 0.0;
        }
        Ft -= Particles[i]->Props.Gv * Particles[i]->Props.m * Particles[i]->v;
        A[i] = Ft / Particles[i]->Props.m;

        double Ix = Particles[i]->I(0), Iy = Particles[i]->I(1), Iz = Particles[i]->I(2);
        Vec3_t Tt = Particles[i]->T;
        Vec3_t w = Particles[i]->w;    // current body-frame angular velocity
        if (Particles[i]->wxf)
        {
            Tt(0) = 0.0;
        }
        if (Particles[i]->wyf)
        {
            Tt(1) = 0.0;
        }
        if (Particles[i]->wzf)
        {
            Tt(2) = 0.0;
        }
        Tt -= Particles[i]->Props.Gm * Vec3_t(Ix*w(0), Iy*w(1), Iz*w(2));
        Wdot[i](0) = (Tt(0) + (Iy - Iz) * w(1) * w(2)) / Ix;
        Wdot[i](1) = (Tt(1) + (Iz - Ix) * w(0) * w(2)) / Iy;
        Wdot[i](2) = (Tt(2) + (Ix - Iy) * w(0) * w(1)) / Iz;
    }
}

inline void Domain::SelectStages (void)
{
    // One iteration is split into three stages so that no time loop tests the integrator
    // and a coupled solver can put its own work between the forces and the move. Position
    // Verlet has no pre-force stage; velocity Verlet has both around the shared force pass.
    if (UseVelocityVerlet)
    {
        pPreForce  = &Domain::PreForceVV;
        pPostForce = &Domain::PostForceVV;
    }
    else
    {
        pPreForce  = NULL;
        pPostForce = &Domain::PostForcePV;
    }
#ifdef USE_CUDA
    // The CUDA force kernels are the same for both integrators, so one function serves them.
    pCalcForce = &Domain::CalcForces;
#else
    // On the CPU the accumulation differs (locks with the half-step velocities versus
    // per-thread arrays summed afterwards), so the force pass is integrator-specific.
    pCalcForce = UseVelocityVerlet ? &Domain::CalcForcesVV : &Domain::CalcForcesPV;
#endif
    // Re-apply the contact-kernel choice, because SetEnergyBalance may have been called
    // before the input file set the contact law.
    SetEnergyBalance(EnergyBalance);
}

#ifdef USE_CUDA
inline void Domain::CalcForces (void)
{
    // Both integrators evaluate exactly the same force expressions: velocity Verlet only
    // changes the particle state the kernels read (VerletStep1 has already put the
    // half-step velocities into DPar.v), never the force evaluation itself.
    if (demaux.nvvint > 0)
    {
        pForceVV<<<(demaux.nvvint+Nthread-1)/Nthread, Nthread>>>(pInteractons, pComInteractons, pDynInteractonsVV, pParticlesCU, pDynParticlesCU, pdemaux, pExtraParams);
    }
    if (demaux.neeint > 0)
    {
        pForceEE<<<(demaux.neeint+Nthread-1)/Nthread, Nthread>>>(pEdgesCU, pVertsCU, pInteractons, pComInteractons, pDynInteractonsEE, pParticlesCU, pDynParticlesCU, pdemaux, pExtraParams);
    }
    if (demaux.nvfint > 0)
    {
        pForceVF<<<(demaux.nvfint+Nthread-1)/Nthread, Nthread>>>(pFacesCU, pFacidCU, pVertsCU, pInteractons, pComInteractons, pDynInteractonsVF, pParticlesCU, pDynParticlesCU, pdemaux, pExtraParams);
    }
    if (demaux.nfvint > 0)
    {
        pForceFV<<<(demaux.nfvint+Nthread-1)/Nthread, Nthread>>>(pFacesCU, pFacidCU, pVertsCU, pInteractons, pComInteractons, pDynInteractonsFV, pParticlesCU, pDynParticlesCU, pdemaux, pExtraParams);
    }
}

inline void Domain::PreForceVV (void)
{
    // 1. Half step (translational and rotational) with the forces of the previous step.
    pVerletStep1<<<(demaux.nparts+Nthread-1)/Nthread, Nthread>>>(pVertsCU, pParticlesCU, pDynParticlesCU, pA, pdemaux);
    if (RotPar)
    {
        pOrientationUpdate<<<(demaux.nparts+Nthread-1)/Nthread, Nthread>>>(pVertsCU, pParticlesCU, pDynParticlesCU, pWdot, pdemaux);
    }

    // 2. List validity on the post-drift geometry. The drift above can create contacts
    //    that are absent from the candidate list (built before the drift), so the check
    //    and the rebuild run here, before the force kernels, with the same geometric
    //    criterion as the candidate cutoff: rebuild once the accumulated displacement of
    //    any particle reaches the Verlet allowance (D_max >= Alpha).
    MaxD<<<demaux.nverts/Nthread+1, Nthread>>>(pVertsCU, pVertsoCU, pMaxDCU, pdemaux);
    size_t const nmaxblocks = demaux.nverts/Nthread+1;
    real maxdis_pre = *thrust::max_element(bMaxDCU.begin(),bMaxDCU.begin()+nmaxblocks);
    if (maxdis_pre >= Alpha)
    {
        NumUp++;
        IterUp     += iter - IterUpBase;
        IterUpBase  = iter;
        UpdateContactsDevicePreForce();
    }
}

inline void Domain::PostForceVV (void)
{
    // Full-step velocity update with the forces just computed.
    pFinalizeVelocity<<<(demaux.nparts+Nthread-1)/Nthread, Nthread>>>(pParticlesCU, pDynParticlesCU, pA, pdemaux);
    if (RotPar)
    {
        pFinalizeRotation<<<(demaux.nparts+Nthread-1)/Nthread, Nthread>>>(pParticlesCU, pDynParticlesCU, pWdot, pdemaux);
    }
    demaux.iter++;
    demaux.Time += Dt;
}

inline void Domain::PostForcePV (void)
{
    // Move.
    if (pMove != NULL)
    {
        pMove<<<demaux.nparts/Nthread+1,Nthread>>>(pVertsCU, pParticlesCU, pDynParticlesCU, pdemaux, RotPar, pExtraParams);
    }
    else
    {
        pTranslate<<<demaux.nparts/Nthread+1,Nthread>>>(pVertsCU, pParticlesCU, pDynParticlesCU, pdemaux, pExtraParams);
        if (RotPar)
        {
            pRotate<<<demaux.nparts/Nthread+1,Nthread>>>(pVertsCU, pParticlesCU, pDynParticlesCU, pdemaux, pExtraParams);
        }
    }

    // List validity after the move.
    MaxD<<<demaux.nverts/Nthread+1, Nthread>>>(pVertsCU, pVertsoCU, pMaxDCU, pdemaux);
    demaux.iter++;
    demaux.Time += Dt;
    size_t const nmaxblocks = demaux.nverts/Nthread+1;
    real maxdis = *thrust::max_element(bMaxDCU.begin(),bMaxDCU.begin()+nmaxblocks);
    if (maxdis > Alpha)
    {
        NumUp++;
        IterUp     += iter - IterUpBase;
        IterUpBase  = iter;
        UpdateContactsDevice();
    }
}

#else // CPU

inline void Domain::CalcForcesVV (void)
{
    // Forces with the half-step velocities: install them, then accumulate.
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Particles.Size(); i++)
    {
        Particles[i]->v = Particles[i]->v_half;
        Particles[i]->w = Particles[i]->w_half;
        Particles[i]->UpdateRotCacheIfChanged();
        Particles[i]->F = Particles[i]->Ff;
        Particles[i]->T = Particles[i]->Tf;
    }
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Interactons.Size(); i++)
    {
        Interactons[i]->CalcForce(Dt, Per, iter, ContactLaw, SphereCoulombMode, SphereTensileCutoff, SphereFirstContactCorrection);
        omp_set_lock  (&Interactons[i]->P1->lck);
        Interactons[i]->P1->F += Interactons[i]->F1;
        Interactons[i]->P1->T += Interactons[i]->T1;
        omp_unset_lock(&Interactons[i]->P1->lck);
        omp_set_lock  (&Interactons[i]->P2->lck);
        Interactons[i]->P2->F += Interactons[i]->F2;
        Interactons[i]->P2->T += Interactons[i]->T2;
        omp_unset_lock(&Interactons[i]->P2->lck);
    }
    if (MostlySpheres && ContactLaw==0)
    {
        CalcForceSphere();
    }
}

inline void Domain::CalcForcesPV (void)
{
    // 1. Fixed forces and torques.
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Particles.Size(); i++)
    {
        Particles[i]->F = Particles[i]->Ff;
        Particles[i]->T = Particles[i]->Tf;
    }

    // 2. Clear the per-thread accumulators.
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Nproc; i++)
    {
        for (size_t j=0; j<Particles.Size(); j++)
        {
            MTD[i].F[j] = OrthoSys::O;
            MTD[i].T[j] = OrthoSys::O;
        }
    }

    // 3. Contact forces.
    #pragma omp parallel for schedule(guided) num_threads(Nproc)
    for (size_t i=0; i<Interactons.Size(); i++)
    {
        if (Interactons[i]->CalcForce(Dt,Per,iter,ContactLaw,SphereCoulombMode,SphereTensileCutoff,SphereFirstContactCorrection))
        {
            // NOTE: this used to dump Save(FileKey+"_error") + WriteXDMF here.  Solve no
            // longer writes anything by itself -- saving is the caller's decision, and an
            // automatic dump is especially unwelcome now that a saved file also carries
            // the friction maps and can be very large.
            std::cout << "Maximun overlap detected between particles at time " << Time << std::endl;
            std::cout << "Iteration number                                   " << iter << std::endl;
            sleep(1);
            throw new Fatal("Maximun overlap detected between particles");
        }
        size_t tid = omp_get_thread_num();
        MTD[tid].F[Interactons[i]->I1] += Interactons[i]->F1;
        MTD[tid].T[Interactons[i]->I1] += Interactons[i]->T1;
        MTD[tid].F[Interactons[i]->I2] += Interactons[i]->F2;
        MTD[tid].T[Interactons[i]->I2] += Interactons[i]->T2;
    }

    // 4. Sum the per-thread contributions.
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t ip=0; ip<Particles.Size(); ip++)
    {
        for (size_t it=0; it<Nproc; it++)
        {
            Particles[ip]->F += MTD[it].F[ip];
            Particles[ip]->T += MTD[it].T[ip];
        }
    }
    if (MostlySpheres && ContactLaw==0)
    {
        CalcForceSphere();
    }
}

inline void Domain::PreForceVV (void)
{
    // 1. Half step (translational and rotational) with the forces of the previous step.
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Particles.Size(); i++)
    {
        Particles[i]->UpdateVelocityHalf(Dt);
        if (RotPar)
        {
            Particles[i]->UpdateAngularVelocityHalf(Dt);
        }
    }

    // 2. Drift with the half-step velocities.
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Particles.Size(); i++)
    {
        Particles[i]->TranslateVelVerlet(Dt);
        if (RotPar)
        {
            Particles[i]->RotateVelVerlet(Dt);
        }
    }

    // 3. List validity on the post-drift geometry. The drift above can create contacts
    //    absent from the candidate list; the rebuild runs here, before the forces, with
    //    the regular CPU convention (displacement since the last valid list).
    for (size_t i=0; i<Nproc; i++)
    {
        MTD[i].Dmx = 0.0;
    }
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Particles.Size(); i++)
    {
        double mpd = Particles[i]->MaxDisplacement();
        if (mpd > MTD[omp_get_thread_num()].Dmx)
        {
            MTD[omp_get_thread_num()].Dmx = mpd;
        }
    }
    double maxdis_pre = 0.0;
    for (size_t i=0; i<Nproc; i++)
    {
        if (maxdis_pre < MTD[i].Dmx)
        {
            maxdis_pre = MTD[i].Dmx;
        }
    }
    if (maxdis_pre >= Alpha)
    {
        UpdateContacts();
    }
    else
    {
        ContactDispGlobal() = maxdis_pre;
    }
}

inline void Domain::PostForceVV (void)
{
    // Full-step velocity update with the forces just computed, measuring the
    // displacement this step produced.
    for (size_t i=0; i<Nproc; i++)
    {
        MTD[i].Dmx = 0.0;
    }
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Particles.Size(); i++)
    {
        Particles[i]->UpdateVelocityFull(Dt);
        if (RotPar)
        {
            Particles[i]->UpdateAngularVelocityFull(Dt);
        }
        if (Particles[i]->MaxDisplacement() > MTD[omp_get_thread_num()].Dmx)
        {
            MTD[omp_get_thread_num()].Dmx = Particles[i]->MaxDisplacement();
        }
    }
    double maxdis = 0.0;
    for (size_t i=0; i<Nproc; i++)
    {
        if (maxdis < MTD[i].Dmx)
        {
            maxdis = MTD[i].Dmx;
        }
    }
    if (maxdis > Alpha)
    {
        UpdateContacts();
    }
}

inline void Domain::PostForcePV (void)
{
    // Reset the per-thread displacement accumulators before the move measures them.
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Nproc; i++)
    {
        MTD[i].Dmx = 0.0;
    }

    // Move.
    if (RotPar)
    {
        #pragma omp parallel for schedule(static) num_threads(Nproc)
        for (size_t i=0; i<Particles.Size(); i++)
        {
            Particles[i]->Translate(Dt);
            Particles[i]->Rotate(Dt);
            if (Particles[i]->MaxDisplacement() > MTD[omp_get_thread_num()].Dmx)
            {
                MTD[omp_get_thread_num()].Dmx = Particles[i]->MaxDisplacement();
            }
        }
    }
    else
    {
        #pragma omp parallel for schedule(static) num_threads(Nproc)
        for (size_t i=0; i<Particles.Size(); i++)
        {
            Particles[i]->Translate(Dt);
            if (Particles[i]->MaxDisplacement() > MTD[omp_get_thread_num()].Dmx)
            {
                MTD[omp_get_thread_num()].Dmx = Particles[i]->MaxDisplacement();
            }
        }
    }

    // List validity after the move.
    double maxdis = 0.0;
    for (size_t i=0; i<Nproc; i++)
    {
        if (maxdis < MTD[i].Dmx)
        {
            maxdis = MTD[i].Dmx;
        }
    }
    if (maxdis > Alpha)
    {
        UpdateContacts();
    }
    else
    {
        ContactDispGlobal() += maxdis;
    }
}

#endif // USE_CUDA

inline void Domain::WriteBF (char const * FileKey)
{
    size_t n_fn = 0;
    size_t n_rl = 0;

    for (auto it=PairtoCInt.begin();it!=PairtoCInt.end();++it)
    {
        // Report a contact when the interaction detects an overlap (Nc counts
        // active feature contacts, this works for spheres and polyhedra alike)
        // or when it carries a nonzero contact-force component.
        if (HasContactOutput(*it->second))
        {
            n_fn++;
            if (it->second->P1->Verts.Size()==1&&it->second->P2->Verts.Size()==1) n_rl++;
        }
    }

    if (n_fn==0 && BInteractons.Size()==0) return;
    
    String fn(FileKey);
    fn.append(".h5");
    hid_t     file_id;
    file_id = H5Fcreate(fn.CStr(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);

    float  *  Fnnet = new float[3*n_fn];
    float  *  Ftnet = new float[3*n_fn];
    float  *  Froll = new float[3*n_fn];
    float  *  Fndpot = new float[3*n_fn];
    float  *  Ftdpot = new float[3*n_fn];
    float  * Branch = new float[3*n_fn];
    float  *   Orig = new float[3*n_fn];
    float  *   Fdvv = new float[3*n_fn];
    float  * Overlap = new float[n_fn];

    int    *    ID1 = new   int[  n_fn];
    int    *    ID2 = new   int[  n_fn];

    size_t idx = 0;

    // Saving Collision forces
    for (auto it=PairtoCInt.begin();it!=PairtoCInt.end();++it)
    {
        // Same criterion as the counting loop: overlap (any shape) or net force
        if (HasContactOutput(*it->second))
        {
            Overlap[idx] = float(it->second->NormalOverlap);
            Fnnet [3*idx  ] = float(it->second->Fnet  (0));
            Fnnet [3*idx+1] = float(it->second->Fnet  (1));
            Fnnet [3*idx+2] = float(it->second->Fnet  (2));
            Ftnet [3*idx  ] = float(it->second->Ftnet (0));
            Ftnet [3*idx+1] = float(it->second->Ftnet (1));
            Ftnet [3*idx+2] = float(it->second->Ftnet (2));
            Fndpot[3*idx  ] = float(it->second->Fndpot (0));
            Fndpot[3*idx+1] = float(it->second->Fndpot (1));
            Fndpot[3*idx+2] = float(it->second->Fndpot (2));
            Ftdpot[3*idx  ] = float(it->second->Ftdpot (0));
            Ftdpot[3*idx+1] = float(it->second->Ftdpot (1));
            Ftdpot[3*idx+2] = float(it->second->Ftdpot (2));
            Froll[3*idx] = Froll[3*idx+1] = Froll[3*idx+2] = 0.0f;
        if (it->second->P1->Verts.Size()==1 && it->second->P2->Verts.Size()==1)
        {
            DEM::CInteractonSphere * Cis = dynamic_cast<DEM::CInteractonSphere*>(it->second);
            Fdvv [3*idx  ] = float(Cis->Fdvv(0)); // retrieve the data from the interaction
            Fdvv [3*idx+1] = float(Cis->Fdvv(1));
            Fdvv [3*idx+2] = float(Cis->Fdvv(2));
            Froll[3*idx  ] = float(Cis->Fdr(0));
            Froll[3*idx+1] = float(Cis->Fdr(1));
            Froll[3*idx+2] = float(Cis->Fdr(2));
        }
        else
        {
            Fdvv [3*idx  ] = 0.0f;
            Fdvv [3*idx+1] = 0.0f;
            Fdvv [3*idx+2] = 0.0f;
        }

            //Branch[3*idx  ] = float(it->second->P1->x(0)-it->second->P2->x(0));
            //Branch[3*idx+1] = float(it->second->P1->x(1)-it->second->P2->x(1)); 
            //Branch[3*idx+2] = float(it->second->P1->x(2)-it->second->P2->x(2)); 
            Branch[3*idx  ] = float(it->second->Branch(0));
            Branch[3*idx+1] = float(it->second->Branch(1)); 
            Branch[3*idx+2] = float(it->second->Branch(2)); 
            //Orig  [3*idx  ] = 0.5*float(it->second->P1->x(0)+it->second->P2->x(0));
            //Orig  [3*idx+1] = 0.5*float(it->second->P1->x(1)+it->second->P2->x(1)); 
            //Orig  [3*idx+2] = 0.5*float(it->second->P1->x(2)+it->second->P2->x(2)); 
            Orig  [3*idx  ] = float(it->second->P2->x(0));
            Orig  [3*idx+1] = float(it->second->P2->x(1)); 
            Orig  [3*idx+2] = float(it->second->P2->x(2)); 
            ID1   [idx]     = int  (it->second->P1->Index);
            ID2   [idx]     = int  (it->second->P2->Index);
            idx++;
        }
    }

    hsize_t dims[1];
    dims[0] = 3*n_fn;
    String dsname;
    dsname.Printf("Normal");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Fnnet );
    dsname.Printf("Tangential");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Ftnet );
    if (n_rl>0)
    {
    dsname.Printf("Rolling");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Froll );
    }
    dsname.Printf("Branch");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Branch);
    dsname.Printf("Position");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Orig);
    if (EmitEnergyBalance())
    {
        dsname.Printf("TangentialOverlap");
        H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Fdvv );
        dsname.Printf("DashpotForceNormal");
        H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Fndpot );
        dsname.Printf("DashpotForceTangential");
        H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Ftdpot );
    }

    dims[0] = n_fn;
    if (EmitEnergyBalance())
    {
        dsname.Printf("NormalOverlap");
        H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Overlap);
    }
    dsname.Printf("ID1");
    H5LTmake_dataset_int  (file_id,dsname.CStr(),1,dims,ID1   );
    dsname.Printf("ID2");
    H5LTmake_dataset_int  (file_id,dsname.CStr(),1,dims,ID2   );

    delete [] Overlap;
    delete [] Fnnet;
    delete [] Ftnet;
    delete [] Froll;
    delete [] Branch;
    delete [] Orig;
    delete [] ID1;
    delete [] ID2;

    // new allocations to delete
    delete [] Fdvv;
    delete [] Fndpot;
    delete [] Ftdpot;

    //Saving Cohesive forces
    if (BInteractons.Size()>0)
    {
    float  *  Bnnet = new float[3*BInteractons.Size()];
    float  *  Btnet = new float[3*BInteractons.Size()];
    float  *  BOrig = new float[3*BInteractons.Size()];
    int    *  BVal  = new   int[  BInteractons.Size()];
    int    *  BID1  = new   int[  BInteractons.Size()];
    int    *  BID2  = new   int[  BInteractons.Size()];

    idx = 0;
    for (size_t i=0;i<BInteractons.Size();i++)
    {
        Bnnet [3*idx  ] = float(BInteractons[i]->Fnet  (0));
        Bnnet [3*idx+1] = float(BInteractons[i]->Fnet  (1));
        Bnnet [3*idx+2] = float(BInteractons[i]->Fnet  (2));
        Btnet [3*idx  ] = float(BInteractons[i]->Ftnet (0));
        Btnet [3*idx+1] = float(BInteractons[i]->Ftnet (1));
        Btnet [3*idx+2] = float(BInteractons[i]->Ftnet (2));
        BOrig [3*idx  ] = float(BInteractons[i]->xnet(0));
        BOrig [3*idx+1] = float(BInteractons[i]->xnet(1)); 
        BOrig [3*idx+2] = float(BInteractons[i]->xnet(2)); 
        BVal  [idx]     = int  (BInteractons[i]->valid);
        BID1  [idx]     = int  (BInteractons[i]->P1->Index);
        BID2  [idx]     = int  (BInteractons[i]->P2->Index);
        idx++;

    }
    hsize_t dims[1];
    dims[0] = 3*BInteractons.Size();
    String dsname;
    dsname.Printf("BNormal");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Bnnet );
    dsname.Printf("BTangential");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Btnet );
    dsname.Printf("BPosition");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,BOrig );
    dims[0] = BInteractons.Size();
    dsname.Printf("BVal");
    H5LTmake_dataset_int  (file_id,dsname.CStr(),1,dims,BVal  );
    dsname.Printf("BID1");
    H5LTmake_dataset_int  (file_id,dsname.CStr(),1,dims,BID1  );
    dsname.Printf("BID2");
    H5LTmake_dataset_int  (file_id,dsname.CStr(),1,dims,BID2  );

    delete [] Bnnet;
    delete [] Btnet;
    delete [] BOrig;
    delete [] BVal ;
    delete [] BID1 ;
    delete [] BID2 ;


    }


    //Closing the file
    H5Fflush(file_id,H5F_SCOPE_GLOBAL);
    H5Fclose(file_id);

    std::ostringstream oss;
    oss << "<?xml version=\"1.0\" ?>\n";
    oss << "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n";
    oss << "<Xdmf Version=\"2.0\">\n";
    oss << " <Domain>\n";
    oss << "   <Grid Name=\"BranchForce\" GridType=\"Uniform\">\n";
    oss << "     <Topology TopologyType=\"Polyvertex\" NumberOfElements=\"" << n_fn << "\"/>\n";
    oss << "     <Geometry GeometryType=\"XYZ\">\n";
    oss << "       <DataItem Format=\"HDF\" NumberType=\"Float\" Precision=\"4\" Dimensions=\"" << n_fn << " 3\" >\n";
    oss << "        " << fn.CStr() <<":/Position \n";
    oss << "       </DataItem>\n";
    oss << "     </Geometry>\n";
    oss << "     <Attribute Name=\"Normal\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << n_fn << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/Normal \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Tangential\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << n_fn << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/Tangential \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    if (n_rl>0)
    {
    oss << "     <Attribute Name=\"Rolling\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << n_fn << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/Rolling \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    }
    oss << "     <Attribute Name=\"Branch\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << n_fn << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/Branch \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"ID1\" AttributeType=\"Scalar\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << n_fn << "\" NumberType=\"Int\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/ID1 \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"ID2\" AttributeType=\"Scalar\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << n_fn << "\" NumberType=\"Int\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/ID2 \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";

    if (EmitEnergyBalance())
    {
        oss << "     <Attribute Name=\"Normal Overlap\" AttributeType=\"Scalar\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << n_fn << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/NormalOverlap \n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";

        oss << "     <Attribute Name=\"Tangential Overlap\" AttributeType=\"Vector\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << n_fn << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/TangentialOverlap \n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";

        oss << "     <Attribute Name=\"Dashpot Force Normal\" AttributeType=\"Vector\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << n_fn << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/DashpotForceNormal \n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";

        oss << "     <Attribute Name=\"Dashpot Force Tangential\" AttributeType=\"Vector\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << n_fn << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/DashpotForceTangential \n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
    }



    oss << "   </Grid>\n";


    if (BInteractons.Size()>0)
    {
    oss << "   <Grid Name=\"CohesiveForce\" GridType=\"Uniform\">\n";
    oss << "     <Topology TopologyType=\"Polyvertex\" NumberOfElements=\"" << BInteractons.Size() << "\"/>\n";
    oss << "     <Geometry GeometryType=\"XYZ\">\n";
    oss << "       <DataItem Format=\"HDF\" NumberType=\"Float\" Precision=\"4\" Dimensions=\"" << BInteractons.Size() << " 3\" >\n";
    oss << "        " << fn.CStr() <<":/BPosition \n";
    oss << "       </DataItem>\n";
    oss << "     </Geometry>\n";
    oss << "     <Attribute Name=\"BNormal\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << BInteractons.Size() << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/BNormal \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"BTangential\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << BInteractons.Size() << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/BTangential \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"BVal\" AttributeType=\"Scalar\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << BInteractons.Size() << "\" NumberType=\"Int\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/BVal \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"BID1\" AttributeType=\"Scalar\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << BInteractons.Size() << "\" NumberType=\"Int\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/BID1 \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"BID2\" AttributeType=\"Scalar\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << BInteractons.Size() << "\" NumberType=\"Int\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/BID2 \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "   </Grid>\n";
    }
    oss << " </Domain>\n";
    oss << "</Xdmf>\n";
    
    fn = FileKey;
    fn.append(".xmf");
    std::ofstream of(fn.CStr(), std::ios::out);
    of << oss.str();
    of.close();
}


inline void Domain::WriteXDMF (char const * FileKey)
{
    size_t N_Faces = 0;
    size_t N_Verts = 0;
    size_t N_Edges = 0;
    for (size_t i=0; i<Particles.Size(); i++) 
    { 
        if (Particles[i]->Edges.Size()==1) N_Edges++;
        for (size_t j=0;j<Particles[i]->Faces.Size();j++)
        {
            N_Faces += Particles[i]->Faces[j]->Edges.Size();
        }
        N_Verts += Particles[i]->Verts.Size() + Particles[i]->Faces.Size();
    }

    String fn(FileKey);
    fn.append(".h5");
    hid_t     file_id;
    file_id = H5Fcreate(fn.CStr(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);

    if (N_Faces>0)
    {

        //Geometric information
        float  * Verts   = new float [3*N_Verts];
        int    * FaceCon = new int   [3*N_Faces];
        
        //Atributes
        int    * Tags    = new int   [  N_Faces];
        int    * Clus    = new int   [  N_Faces];
        float  * Vel     = new float [  N_Faces];
        float  * Ome     = new float [  N_Faces];
        //float  * Stress  = new float [9*N_Faces];

        size_t n_verts = 0;
        size_t n_faces = 0;
        size_t n_attrs = 0;
        //size_t n_attrv = 0;
        //size_t n_attrt = 0;
        for (size_t i=0;i<Particles.Size();i++)
        {
            Particle * Pa = Particles[i];
            size_t n_refv = n_verts/3;
            Array<Vec3_t> Vtemp(Pa->Verts.Size());
            Array<Vec3_t> Vres (Pa->Verts.Size());
            for (size_t j=0;j<Pa->Verts.Size();j++)
            {
                Vtemp[j] = *Pa->Verts[j];
                Vres [j] = *Pa->Verts[j];
            }
            double multiplier = 0.0;
            if (Dilate&&Pa->Eroded&&Pa->Faces.Size()>=4)
            {
                DEM::Dilation(Vtemp,Pa->EdgeCon,Pa->FaceCon,Vres,Pa->Props.R);
                multiplier = 1.0;
            }
            for (size_t j=0;j<Pa->Verts.Size();j++)
            {
                //Verts[n_verts++] = (float) (*Pa->Verts[j])(0);
                //Verts[n_verts++] = (float) (*Pa->Verts[j])(1);
                //Verts[n_verts++] = (float) (*Pa->Verts[j])(2);
                Verts[n_verts++] = float(Vres[j](0));
                Verts[n_verts++] = float(Vres[j](1));
                Verts[n_verts++] = float(Vres[j](2));
            }
            size_t n_reff = n_verts/3;
            for (size_t j=0;j<Pa->FaceCon.Size();j++)
            {
                Vec3_t C,N;
                Pa->Faces[j]->Centroid(C);
                Pa->Faces[j]->Normal(N);
                Verts[n_verts++] = float(C(0) + multiplier*Pa->Props.R*N(0));
                Verts[n_verts++] = float(C(1) + multiplier*Pa->Props.R*N(1));
                Verts[n_verts++] = float(C(2) + multiplier*Pa->Props.R*N(2));
                //Verts[n_verts++] = (float) C(0);
                //Verts[n_verts++] = (float) C(1);
                //Verts[n_verts++] = (float) C(2);
                for (size_t k=0;k<Pa->FaceCon[j].Size();k++)
                {
                    size_t nin = Pa->FaceCon[j][k];
                    size_t nen = Pa->FaceCon[j][(k+1)%Pa->FaceCon[j].Size()];
                    FaceCon[n_faces++] = int(n_reff + j);  
                    FaceCon[n_faces++] = int(n_refv + nin);
                    FaceCon[n_faces++] = int(n_refv + nen);

                    //Writing the attributes
                    Tags  [n_attrs] = int(Pa->Tag);
                    Clus  [n_attrs] = size_t(Pa->Cluster);
                    Vel   [n_attrs] = float(norm(Pa->v));
                    Ome   [n_attrs] = float(norm(Pa->w));
                    n_attrs++;

                    //Vel [n_attrv  ] = (float) Pa->v(0);
                    //Vel [n_attrv+1] = (float) Pa->v(1);
                    //Vel [n_attrv+2] = (float) Pa->v(2);
                    //n_attrv += 3;

                    //Stress[n_attrt  ] = (float) Pa->M(0,0);
                    //Stress[n_attrt+1] = (float) Pa->M(1,0);
                    //Stress[n_attrt+2] = (float) Pa->M(2,0);
                    //Stress[n_attrt+3] = (float) Pa->M(0,1);
                    //Stress[n_attrt+4] = (float) Pa->M(1,1);
                    //Stress[n_attrt+5] = (float) Pa->M(2,1);
                    //Stress[n_attrt+6] = (float) Pa->M(0,2);
                    //Stress[n_attrt+7] = (float) Pa->M(1,2);
                    //Stress[n_attrt+8] = (float) Pa->M(2,2);
                    //n_attrt += 9;
                }
            }
        }

        //Write the data
        hsize_t dims[1];
        String dsname;
        dims[0] = 3*N_Verts;
        dsname.Printf("Verts");
        H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Verts);
        dims[0] = 3*N_Faces;
        dsname.Printf("FaceCon");
        H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,FaceCon);
        dims[0] = N_Faces;
        dsname.Printf("Tag");
        H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,Tags   );
        dims[0] = N_Faces;
        dsname.Printf("Cluster");
        H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,Clus   );
        dims[0] = N_Faces;
        dsname.Printf("Velocity");
        H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Vel);
        dims[0] = N_Faces;
        dsname.Printf("AngVelocity");
        H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Ome);
        
        //Erasing the data
        delete [] Verts;
        delete [] FaceCon;
        delete [] Tags;
        delete [] Clus;
        delete [] Vel;
        delete [] Ome;
        //delete [] Stress;
    }
    // Storing center of mass data
    
    float * Radius = new float[  Particles.Size()];
    float * Posvec = new float[3*Particles.Size()];
    float * Rod    = new float[3*Particles.Size()];
    float * Velvec = new float[3*Particles.Size()];
    float * Omevec = new float[3*Particles.Size()];
    float * Aomvec = new float[3*Particles.Size()];
    float * Amovec = new float[3*Particles.Size()];
    float * Ufovec = new float[3*Particles.Size()];
    float * Hfovec = new float[3*Particles.Size()];
    float * Quater = new float[4*Particles.Size()];
    float * Inertm = new float[6*Particles.Size()];
    float * Ekin   = new float[  Particles.Size()];
    int   * Tag    = new int  [  Particles.Size()];

    for (size_t i=0;i<Particles.Size();i++)
    {
        Mat3_t Inertia,Inertiar,R,Rt,t;
        Inertia(0,0) = Particles[i]->I(0); Inertia(0,1) = 0.0; Inertia(0,2) = 0.0;
        Inertia(1,1) = Particles[i]->I(1); Inertia(1,0) = 0.0; Inertia(1,2) = 0.0;
        Inertia(2,2) = Particles[i]->I(2); Inertia(2,0) = 0.0; Inertia(2,1) = 0.0;

        RotationMatrix(Particles[i]->Q,R);
        Rt = ~R;

        Mult(R,Inertia,t);
        Mult(t,Rt,Inertiar);

        Vec3_t Ao,Ome,L,t1,t2;
        Rotation(Particles[i]->w,Particles[i]->Q,Ome);
        Rotation(Particles[i]->wa,Particles[i]->Q,Ao);
        t1 = Particles[i]->I(0)*Particles[i]->w(0),Particles[i]->I(1)*Particles[i]->w(1),Particles[i]->I(2)*Particles[i]->w(2);
        Rotation (t1,Particles[i]->Q,t2);
        L = Particles[i]->Props.m*cross(Particles[i]->x,Particles[i]->v)+t2;


        Particles[i]->Verts.Size()<=2? Radius[i] = float(Particles[i]->Props.R) : Radius[i] = 0.0;
        Posvec[3*i  ] = float(Particles[i]->x(0));
        Posvec[3*i+1] = float(Particles[i]->x(1));
        Posvec[3*i+2] = float(Particles[i]->x(2));
        if (Particles[i]->Edges.Size()==1)
        {
        Vec3_t V1 = *Particles[i]->Verts[1];
        Vec3_t V0 = *Particles[i]->Verts[0];
        Rod   [3*i  ] = float(V1(0) - V0(0));
        Rod   [3*i+1] = float(V1(1) - V0(1));
        Rod   [3*i+2] = float(V1(2) - V0(2));
        }
        else
        {
        Rod   [3*i  ] = 0.0;
        Rod   [3*i+1] = 0.0;
        Rod   [3*i+2] = 0.0;
        }
        Velvec[3*i  ] = float(Particles[i]->v(0));
        Velvec[3*i+1] = float(Particles[i]->v(1));
        Velvec[3*i+2] = float(Particles[i]->v(2));
        Omevec[3*i  ] = float(Ome(0));
        Omevec[3*i+1] = float(Ome(1)); 
        Omevec[3*i+2] = float(Ome(2)); 
        Aomvec[3*i  ] = float(Ao(0));
        Aomvec[3*i+1] = float(Ao(1)); 
        Aomvec[3*i+2] = float(Ao(2)); 
        Amovec[3*i  ] = float(L(0));
        Amovec[3*i+1] = float(L(1)); 
        Amovec[3*i+2] = float(L(2)); 
        Ufovec[3*i  ] = (float) Particles[i]->F(0);
        Ufovec[3*i+1] = (float) Particles[i]->F(1); 
        Ufovec[3*i+2] = (float) Particles[i]->F(2); 
        Hfovec[3*i  ] = (float) Particles[i]->Flbm(0);
        Hfovec[3*i+1] = (float) Particles[i]->Flbm(1); 
        Hfovec[3*i+2] = (float) Particles[i]->Flbm(2); 
        Quater[4*i  ] = (float) Particles[i]->Q(0);
        Quater[4*i+1] = (float) Particles[i]->Q(1);
        Quater[4*i+2] = (float) Particles[i]->Q(2);
        Quater[4*i+3] = (float) Particles[i]->Q(3);
        Inertm[6*i  ] = (float) Inertiar(0,0);
        Inertm[6*i+1] = (float) Inertiar(0,1);
        Inertm[6*i+2] = (float) Inertiar(0,2);
        Inertm[6*i+3] = (float) Inertiar(1,1);
        Inertm[6*i+4] = (float) Inertiar(1,2);
        Inertm[6*i+5] = (float) Inertiar(2,2);
        Ekin  [i]     = float(Particles[i]->Ekin+Particles[i]->Erot);
        Tag   [i]     = int  (Particles[i]->Tag);  
    }

    hsize_t dims[1];
    dims[0] = 6*Particles.Size();
    String dsname;
    dsname.Printf("Inertia");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Inertm);
    dims[0] = 4*Particles.Size();
    dsname.Printf("Quaternion");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Quater);
    dims[0] = 3*Particles.Size();
    dsname.Printf("Position");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Posvec);
    dsname.Printf("Rod");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Rod);
    dsname.Printf("PVelocity");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Velvec);
    dsname.Printf("PAngVelocity");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Omevec);
    dsname.Printf("PAngacceleration");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Aomvec);
    dsname.Printf("PAngMomentum");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Amovec);
    dsname.Printf("PUForce");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Ufovec);
    dsname.Printf("PHForce");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Hfovec);
    dims[0] = Particles.Size();
    dsname.Printf("Radius");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Radius);
    dsname.Printf("PEkin");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Ekin);
    dsname.Printf("PTag");
    H5LTmake_dataset_int  (file_id,dsname.CStr(),1,dims,Tag   );


    delete [] Radius;
    delete [] Posvec;
    delete [] Rod;
    delete [] Velvec;
    delete [] Omevec;
    delete [] Aomvec;
    delete [] Amovec;
    delete [] Ufovec;
    delete [] Hfovec;
    delete [] Quater;
    delete [] Inertm;
    delete [] Ekin;
    delete [] Tag;


    //Closing the file
    H5Fflush(file_id,H5F_SCOPE_GLOBAL);
    H5Fclose(file_id);
    

    //Writing xmf file
    std::ostringstream oss;
    std::string ref(fn.CStr());
    std::string::size_type slash = ref.find_last_of("/\\");
    if (slash != std::string::npos) ref = ref.substr(slash + 1);
    oss << "<?xml version=\"1.0\" ?>\n";
    oss << "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n";
    oss << "<Xdmf Version=\"2.0\">\n";
    oss << " <Domain>\n";
    if(N_Faces>0)
    {
    oss << "   <Grid Name=\"DEM_Faces\">\n";
    oss << "     <Topology TopologyType=\"Triangle\" NumberOfElements=\"" << N_Faces << "\">\n";
    oss << "       <DataItem Format=\"HDF\" DataType=\"Int\" Dimensions=\"" << N_Faces << " 3\">\n";
    oss << "        " << ref.c_str() <<":/FaceCon \n";
    oss << "       </DataItem>\n";
    oss << "     </Topology>\n";
    oss << "     <Geometry GeometryType=\"XYZ\">\n";
    oss << "       <DataItem Format=\"HDF\" NumberType=\"Float\" Precision=\"4\" Dimensions=\"" << N_Verts << " 3\" >\n";
    oss << "        " << ref.c_str() <<":/Verts \n";
    oss << "       </DataItem>\n";
    oss << "     </Geometry>\n";
    oss << "     <Attribute Name=\"Tag\" AttributeType=\"Scalar\" Center=\"Cell\">\n";
    oss << "       <DataItem Dimensions=\"" << N_Faces << "\" NumberType=\"Int\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/Tag \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Cluster\" AttributeType=\"Scalar\" Center=\"Cell\">\n";
    oss << "       <DataItem Dimensions=\"" << N_Faces << "\" NumberType=\"Int\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/Cluster \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Velocity\" AttributeType=\"Scalar\" Center=\"Cell\">\n";
    oss << "       <DataItem Dimensions=\"" << N_Faces << "\" NumberType=\"Float\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/Velocity \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"AngVelocity\" AttributeType=\"Scalar\" Center=\"Cell\">\n";
    oss << "       <DataItem Dimensions=\"" << N_Faces << "\" NumberType=\"Float\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/AngVelocity \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "   </Grid>\n";
    }
    oss << "   <Grid Name=\"DEM_Center\" GridType=\"Uniform\">\n";
    oss << "     <Topology TopologyType=\"Polyvertex\" NumberOfElements=\"" << Particles.Size() << "\"/>\n";
    oss << "     <Geometry GeometryType=\"XYZ\">\n";
    oss << "       <DataItem Format=\"HDF\" NumberType=\"Float\" Precision=\"4\" Dimensions=\"" << Particles.Size() << " 3\" >\n";
    oss << "        " << ref.c_str() <<":/Position \n";
    oss << "       </DataItem>\n";
    oss << "     </Geometry>\n";
    oss << "     <Attribute Name=\"PRod\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/Rod\n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Radius\" AttributeType=\"Scalar\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/Radius \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Ekin\" AttributeType=\"Scalar\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/PEkin \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Tag\" AttributeType=\"Scalar\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << "\" NumberType=\"Int\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/PTag \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Velocity\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/PVelocity\n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"AngVel\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/PAngVelocity\n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Angacc\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/PAngacceleration\n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"AngMom\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/PAngMomentum\n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Hforce\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/PHForce\n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Uforce\" AttributeType=\"Vector\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/PUForce\n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "     <Attribute Name=\"Inertia\" AttributeType=\"Tensor6\" Center=\"Node\">\n";
    oss << "       <DataItem Dimensions=\"" << Particles.Size() << " 6\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
    oss << "        " << ref.c_str() <<":/Inertia\n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "   </Grid>\n";
    oss << " </Domain>\n";
    oss << "</Xdmf>\n";


    fn = FileKey;
    fn.append(".xmf");
    std::ofstream of(fn.CStr(), std::ios::out);
    of << oss.str();
    of.close();
}

inline void Domain::WriteFrac (char const * FileKey)
{

    // Counting the number of non valid cohesive interactons
    size_t N_Faces = 0;
    size_t N_Verts = 0;
    size_t nvbi = 0;
    for (size_t i=0;i<BInteractons.Size();i++)
    {
        if (!BInteractons[i]->valid) 
        {
            Particle * P1 = BInteractons[i]->P1;
            Particle * P2 = BInteractons[i]->P2;
            Face     * F1 = P1->Faces[BInteractons[i]->IF1];
            Face     * F2 = P2->Faces[BInteractons[i]->IF2];
            nvbi++;
            N_Faces += F1->Edges.Size();
            N_Faces += F2->Edges.Size();
            N_Verts += F1->Edges.Size() + 1;
            N_Verts += F2->Edges.Size() + 1;
        }
    }

    //std::cout << "1 " << nvbi << std::endl;

    if (nvbi==0) return;

    //Geometric information
    float  * Verts   = new float [3*N_Verts];
    int    * FaceCon = new int   [3*N_Faces];

    //Attributes
    int    * Tags    = new int   [  N_Faces];
       
    size_t n_verts = 0;
    size_t n_faces = 0;
    size_t n_attrs = 0;
    for (size_t i=0;i<BInteractons.Size();i++)
    {
        if (BInteractons[i]->valid) continue;
        Particle * P1 = BInteractons[i]->P1;
        Particle * P2 = BInteractons[i]->P2;
        size_t    IF1 = BInteractons[i]->IF1;
        size_t    IF2 = BInteractons[i]->IF2;
        //std::cout << P1 << " " << P2 <<std::endl;

        //For P1
        {
            size_t n_refv = n_verts/3;
            Array<Vec3_t> Vtemp(P1->Verts.Size());
            Array<Vec3_t> Vres (P1->Verts.Size());
            for (size_t j=0;j<P1->Verts.Size();j++)
            {
                Vtemp[j] = *P1->Verts[j];
                Vres [j] = *P1->Verts[j];
            }
            double multiplier = 0.0;
            if (P1->Eroded&&P1->Faces.Size()>=4)
            {
                DEM::Dilation(Vtemp,P1->EdgeCon,P1->FaceCon,Vres,P1->Props.R);
                multiplier = 1.0;
            }
            for (size_t j=0;j<P1->FaceCon[IF1].Size();j++)
            {
                size_t k = P1->FaceCon[IF1][j];
                Verts[n_verts++] = float(Vres[k](0));
                Verts[n_verts++] = float(Vres[k](1));
                Verts[n_verts++] = float(Vres[k](2));
            }
            size_t n_reff = n_verts/3;
            Vec3_t C,N;
            P1->Faces[IF1]->Centroid(C);
            P1->Faces[IF1]->Normal(N);
            Verts[n_verts++] = float(C(0) + multiplier*P1->Props.R*N(0));
            Verts[n_verts++] = float(C(1) + multiplier*P1->Props.R*N(1));
            Verts[n_verts++] = float(C(2) + multiplier*P1->Props.R*N(2));
            for (size_t j=0;j<P1->FaceCon[IF1].Size();j++)
            {
                FaceCon[n_faces++] = int(n_reff);  
                FaceCon[n_faces++] = int(n_refv + j);
                FaceCon[n_faces++] = int(n_refv + (j+1)%(P1->FaceCon[IF1].Size()));
                Tags   [n_attrs]   = int(P1->Tag);
                n_attrs++;
            }
        }
        //std::cout << "2" << std::endl;
        //For P2
        {
            size_t n_refv = n_verts/3;
            Array<Vec3_t> Vtemp(P2->Verts.Size());
            Array<Vec3_t> Vres (P2->Verts.Size());
            for (size_t j=0;j<P2->Verts.Size();j++)
            {
                Vtemp[j] = *P2->Verts[j];
                Vres [j] = *P2->Verts[j];
            }
            //std::cout << "3" << std::endl;
            double multiplier = 0.0;
            if (P2->Eroded&&P2->Faces.Size()>=4)
            {
                DEM::Dilation(Vtemp,P2->EdgeCon,P2->FaceCon,Vres,P2->Props.R);
                multiplier = 1.0;
            }
            //std::cout << "4" << std::endl;
            for (size_t j=0;j<P2->FaceCon[IF2].Size();j++)
            {
                size_t k = P2->FaceCon[IF2][j];
                Verts[n_verts++] = float(Vres[k](0));
                Verts[n_verts++] = float(Vres[k](1));
                Verts[n_verts++] = float(Vres[k](2));
            }
            //std::cout << "5" << std::endl;
            size_t n_reff = n_verts/3;
            Vec3_t C,N;
            P2->Faces[IF2]->Centroid(C);
            P2->Faces[IF2]->Normal(N);
            Verts[n_verts++] = float(C(0) + multiplier*P2->Props.R*N(0));
            Verts[n_verts++] = float(C(1) + multiplier*P2->Props.R*N(1));
            Verts[n_verts++] = float(C(2) + multiplier*P2->Props.R*N(2));
            //std::cout << "6" << std::endl;
            for (size_t j=0;j<P2->FaceCon[IF2].Size();j++)
            {
                FaceCon[n_faces++] = int(n_reff);  
                FaceCon[n_faces++] = int(n_refv + j);
                FaceCon[n_faces++] = int(n_refv + (j+1)%(P2->FaceCon[IF2].Size()));
                Tags   [n_attrs]   = int(P2->Tag);
                n_attrs++;
            }
            //std::cout << "7" << std::endl;
        }
    }
    //std::cout << n_faces << " " << N_Faces << std::endl;
    //Write the data
    String fn(FileKey);
    fn.append(".h5");
    hid_t     file_id;
    file_id = H5Fcreate(fn.CStr(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hsize_t dims[1];
    String dsname;
    dims[0] = 3*N_Verts;
    dsname.Printf("Verts");
    H5LTmake_dataset_float(file_id,dsname.CStr(),1,dims,Verts);
    dims[0] = 3*N_Faces;
    dsname.Printf("FaceCon");
    H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,FaceCon);
    dims[0] = N_Faces;
    dsname.Printf("Tag");
    H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,Tags   );

    //Erasing the data
    delete [] Verts;
    delete [] FaceCon;
    delete [] Tags;

    //Closing the file
    H5Fflush(file_id,H5F_SCOPE_GLOBAL);
    H5Fclose(file_id);

    //Writing xmf file
    std::ostringstream oss;
    oss << "<?xml version=\"1.0\" ?>\n";
    oss << "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n";
    oss << "<Xdmf Version=\"2.0\">\n";
    oss << " <Domain>\n";
    oss << "   <Grid Name=\"DEM_Faces\">\n";
    oss << "     <Topology TopologyType=\"Triangle\" NumberOfElements=\"" << N_Faces << "\">\n";
    oss << "       <DataItem Format=\"HDF\" DataType=\"Int\" Dimensions=\"" << N_Faces << " 3\">\n";
    oss << "        " << fn.CStr() <<":/FaceCon \n";
    oss << "       </DataItem>\n";
    oss << "     </Topology>\n";
    oss << "     <Geometry GeometryType=\"XYZ\">\n";
    oss << "       <DataItem Format=\"HDF\" NumberType=\"Float\" Precision=\"4\" Dimensions=\"" << N_Verts << " 3\" >\n";
    oss << "        " << fn.CStr() <<":/Verts \n";
    oss << "       </DataItem>\n";
    oss << "     </Geometry>\n";
    oss << "     <Attribute Name=\"Tag\" AttributeType=\"Scalar\" Center=\"Cell\">\n";
    oss << "       <DataItem Dimensions=\"" << N_Faces << "\" NumberType=\"Int\" Format=\"HDF\">\n";
    oss << "        " << fn.CStr() <<":/Tag \n";
    oss << "       </DataItem>\n";
    oss << "     </Attribute>\n";
    oss << "   </Grid>\n";
    oss << " </Domain>\n";
    oss << "</Xdmf>\n";

    fn = FileKey;
    fn.append(".xmf");
    std::ofstream of(fn.CStr(), std::ios::out);
    of << oss.str();
    of.close();

}

inline void Domain::Save (char const * FileKey)
{

    // Opening the file for writing
    String fn(FileKey);
    fn.append(".hdf5");
    //if (Util::FileExists(fn))
    //{
        //String command;
        //command.Printf("rm %s",fn.CStr());
        //system(command.CStr());
    //}
    hid_t file_id;
    file_id = H5Fcreate(fn.CStr(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);

    // Storing the number of particles in the domain
    int data[1];
    data[0]=Particles.Size();
    hsize_t dims[1];
    dims[0]=1;
    H5LTmake_dataset_int(file_id,"/NP",1,dims,data);

    // Storing information about periodic BCs
    double perdat[1];
    perdat[0]=Xmax;
    H5LTmake_dataset_double(file_id,"/Xmax",1,dims,perdat);
    perdat[0]=Xmin;
    H5LTmake_dataset_double(file_id,"/Xmin",1,dims,perdat);
    perdat[0]=Ymax;
    H5LTmake_dataset_double(file_id,"/Ymax",1,dims,perdat);
    perdat[0]=Ymin;
    H5LTmake_dataset_double(file_id,"/Ymin",1,dims,perdat);
    perdat[0]=Zmax;
    H5LTmake_dataset_double(file_id,"/Zmax",1,dims,perdat);
    perdat[0]=Zmin;
    H5LTmake_dataset_double(file_id,"/Zmin",1,dims,perdat);
    
    // Simulation clock.  Without these a reloaded run would restart at t=0 and the
    // simulation would not actually continue where it left off.
    perdat[0]=Time;
    H5LTmake_dataset_double(file_id,"/Time",1,dims,perdat);
    data[0]=(int)iter;
    H5LTmake_dataset_int(file_id,"/Iter",1,dims,data);
    


    for (size_t i=0; i<Particles.Size(); i++)
    {
        // Creating the string and the group for each particle
        hid_t group_id;
        String par;
        par.Printf("/Particle_%08d",i);
        group_id = H5Gcreate(file_id, par.CStr(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);


        // Storing some scalar variables
        double dat[1];
        dat[0] = Particles[i]->Props.R;
        H5LTmake_dataset_double(group_id,"SR",1,dims,dat);
        dat[0] = Particles[i]->Props.rho;
        H5LTmake_dataset_double(group_id,"Rho",1,dims,dat);
        dat[0] = Particles[i]->Props.m;
        H5LTmake_dataset_double(group_id,"m",1,dims,dat);
        dat[0] = Particles[i]->Props.V;
        H5LTmake_dataset_double(group_id,"V",1,dims,dat);
        dat[0] = Particles[i]->Diam;
        H5LTmake_dataset_double(group_id,"Diam",1,dims,dat);
        dat[0] = Particles[i]->Dmax;
        H5LTmake_dataset_double(group_id,"Dmax",1,dims,dat);
        int datint[1];
        datint[0] = Particles[i]->Index;
        H5LTmake_dataset_int(group_id,"Index",1,dims,datint);


        int tag[1];
        tag[0] = Particles[i]->Tag;
        H5LTmake_dataset_int(group_id,"Tag",1,dims,tag);

        // Storing vectorial variables
        double cd[3];
        hsize_t dd[1];
        dd[0] = 3;

        cd[0]=Particles[i]->x(0);
        cd[1]=Particles[i]->x(1);
        cd[2]=Particles[i]->x(2);
        H5LTmake_dataset_double(group_id,"x",1,dd,cd);

        // Persist both Verlet references.  Load restores them verbatim and does
        // not call InitializeVelocity(), so a continuation starts from the same
        // integrator history as the run that wrote the file.
        cd[0]=Particles[i]->xb(0);
        cd[1]=Particles[i]->xb(1);
        cd[2]=Particles[i]->xb(2);
        H5LTmake_dataset_double(group_id,"xb",1,dd,cd);

        cd[0]=Particles[i]->v(0);
        cd[1]=Particles[i]->v(1);
        cd[2]=Particles[i]->v(2);
        H5LTmake_dataset_double(group_id,"v",1,dd,cd);

        cd[0]=Particles[i]->w(0);
        cd[1]=Particles[i]->w(1);
        cd[2]=Particles[i]->w(2);
        H5LTmake_dataset_double(group_id,"w",1,dd,cd);

        cd[0]=Particles[i]->wb(0);
        cd[1]=Particles[i]->wb(1);
        cd[2]=Particles[i]->wb(2);
        H5LTmake_dataset_double(group_id,"wb",1,dd,cd);

        cd[0]=Particles[i]->I(0);
        cd[1]=Particles[i]->I(1);
        cd[2]=Particles[i]->I(2);
        H5LTmake_dataset_double(group_id,"I",1,dd,cd);

        double cq[4];
        dd[0] = 4;
        cq[0]=Particles[i]->Q(0);
        cq[1]=Particles[i]->Q(1);
        cq[2]=Particles[i]->Q(2);
        cq[3]=Particles[i]->Q(3);
        H5LTmake_dataset_double(group_id,"Q",1,dd,cq);

        // The fixed external force and torque.  These are how a caller applies gravity or any
        // other body force (tdem/test_01 drives its sliding block with Ff = 0,0,-m*g), and they
        // are part of the state: without them a reloaded domain loses its driving force and
        // silently evolves differently while every particle field still looks correct.
        double cf[3];
        dd[0] = 3;
        cf[0]=Particles[i]->Ff(0);
        cf[1]=Particles[i]->Ff(1);
        cf[2]=Particles[i]->Ff(2);
        H5LTmake_dataset_double(group_id,"Ff",1,dd,cf);

        cf[0]=Particles[i]->Tf(0);
        cf[1]=Particles[i]->Tf(1);
        cf[2]=Particles[i]->Tf(2);
        H5LTmake_dataset_double(group_id,"Tf",1,dd,cf);

        // The kinematic constraint flags.  FixVeloc()/FixPos() work entirely by setting these
        // booleans, and IsFree() reads them, so a particle restored without them comes back
        // FREE -- a fixed wall or a clamped boundary silently starts moving.  Eroded, Closed
        // and Cluster are per-particle state that the contact and cohesion code reads.
        int fl[10];
        fl[0]=Particles[i]->vxf?1:0;  fl[1]=Particles[i]->vyf?1:0;  fl[2]=Particles[i]->vzf?1:0;
        fl[3]=Particles[i]->wxf?1:0;  fl[4]=Particles[i]->wyf?1:0;  fl[5]=Particles[i]->wzf?1:0;
        fl[6]=Particles[i]->FixFree?1:0;
        fl[7]=Particles[i]->Eroded?1:0;
        fl[8]=Particles[i]->Closed?1:0;
        fl[9]=Particles[i]->Cluster;
        hsize_t df[1]; df[0]=10;
        H5LTmake_dataset_int(group_id,"Flags",1,df,fl);




        // Storing the number of vertices of each particle
        data[0] = Particles[i]->Verts.Size();
        H5LTmake_dataset_int(group_id,"n_vertices",1,dims,data);
        hid_t gv_id;
        gv_id = H5Gcreate(group_id,"Verts", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

        // Storing each vertex 
        for (size_t j=0;j<Particles[i]->Verts.Size();j++)
        {
            String parv;
            parv.Printf("Verts_%08d",j);
            double cod[3];
            cod[0]=(*Particles[i]->Verts[j])(0);
            cod[1]=(*Particles[i]->Verts[j])(1);
            cod[2]=(*Particles[i]->Verts[j])(2);
            hsize_t dim[1];
            dim[0]=3;
            H5LTmake_dataset_double(gv_id,parv.CStr(),1,dim,cod);
        }
        H5Gclose(gv_id);

        // Number of edges of the particle
        data[0] = Particles[i]->Edges.Size();
        H5LTmake_dataset_int(group_id,"n_edges",1,dims,data);
        gv_id = H5Gcreate(group_id,"Edges", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

        // Edges
        for (size_t j=0;j<Particles[i]->Edges.Size();j++)
        {
            String parv;
            parv.Printf("Edges_%08d",j);
            int co[2];
            co[0] = Particles[i]->EdgeCon[j][0];
            co[1] = Particles[i]->EdgeCon[j][1];
            hsize_t dim[1];
            dim[0] =2;
            H5LTmake_dataset_int(gv_id,parv.CStr(),1,dim,co);
        }
        H5Gclose(gv_id);
        
        // Number of faces of the particle
        data[0] = Particles[i]->Faces.Size();
        H5LTmake_dataset_int(group_id,"n_faces",1,dims,data);
        gv_id = H5Gcreate(group_id,"Faces", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

        // Number of cylinders of the particle
        data[0] = Particles[i]->Cylinders.Size();
        H5LTmake_dataset_int(group_id,"n_cylinders",1,dims,data);
        
        // Faces
        for (size_t j=0;j<Particles[i]->Faces.Size();j++)
        {
            String parv;
            parv.Printf("Faces_%08d",j);
            int co[Particles[i]->FaceCon[j].Size()];
            hsize_t dim[1];
            dim[0]= Particles[i]->FaceCon[j].Size();
            for (size_t k=0;k<Particles[i]->FaceCon[j].Size();k++)
            {
                co[k]=Particles[i]->FaceCon[j][k];
            }
            H5LTmake_dataset_int(gv_id,parv.CStr(),1,dim,co);
        }
        H5Gclose(gv_id);

        // Close the particle group.  Without this the file keeps an open object for every
        // particle, H5Fclose() then fails (and its result is ignored here), the file handle
        // is never actually released, and a later Save() to the same file key dies in
        // H5Fcreate() with "unable to truncate a file which is already open".  That makes
        // repeated checkpointing to one key impossible.
        H5Gclose(group_id);
    }
    // Contact properties for every particle, as one flat (NP,13) array rather than one
    // dataset per particle: the per-particle form costs ~0.6 kB of HDF5 header each, which
    // was megabytes of pure overhead for data that is 8 bytes per field.
    {
        size_t NPp = Particles.Size();
        double * pr = new double[13*NPp];
        for (size_t i=0;i<NPp;i++)
        {
            pr[13*i+0]  = Particles[i]->Props.Kn;
            pr[13*i+1]  = Particles[i]->Props.Kt;
            pr[13*i+2]  = Particles[i]->Props.Bn;
            pr[13*i+3]  = Particles[i]->Props.Bt;
            pr[13*i+4]  = Particles[i]->Props.Bm;
            pr[13*i+5]  = Particles[i]->Props.Gn;
            pr[13*i+6]  = Particles[i]->Props.Gt;
            pr[13*i+7]  = Particles[i]->Props.Gv;
            pr[13*i+8]  = Particles[i]->Props.Gm;
            pr[13*i+9]  = Particles[i]->Props.Mu;
            pr[13*i+10] = Particles[i]->Props.eps;
            pr[13*i+11] = Particles[i]->Props.Beta;
            pr[13*i+12] = Particles[i]->Props.Eta;
        }
        hsize_t dp[2]; dp[0]=NPp; dp[1]=13;
        H5LTmake_dataset_double(file_id,"/ContactProps",2,dp,pr);
        delete [] pr;
    }

    // The per-tag-pair friction coefficient overrides.  ResetContacts applies these only when
    // it CREATES a pair, and Load creates the restored pairs itself, so unless they are saved
    // a reloaded domain silently runs with the particle-derived Mu instead -- exactly the
    // silent-wrong-physics failure this whole feature exists to prevent.
    if (FricCoeff.size()>0)
    {
        size_t nf = FricCoeff.size();
        int    * ft1 = new int   [nf];
        int    * ft2 = new int   [nf];
        double * fm  = new double[nf];
        size_t   k   = 0;
        for (std::map<std::pair<int,int>,double>::const_iterator it=FricCoeff.begin();it!=FricCoeff.end();++it,++k)
        {
            ft1[k] = it->first.first;
            ft2[k] = it->first.second;
            fm [k] = it->second;
        }
        hsize_t df[1]; df[0]=nf;
        H5LTmake_dataset_int   (file_id,"/FricCoeffTag1",1,df,ft1);
        H5LTmake_dataset_int   (file_id,"/FricCoeffTag2",1,df,ft2);
        H5LTmake_dataset_double(file_id,"/FricCoeffMu"  ,1,df,fm );
        delete [] ft1; delete [] ft2; delete [] fm;
    }

    // ---------------------------------------------------------------------------------------
    // Friction maps (the contact history)
    //
    // Solve() ends with DnLoadDevice(), which copies the per-contact tangential and rolling
    // displacements off the GPU back into the CInteracton friction maps -- Fdee/Fdvf/Fdfv for
    // polyhedra and Fdvv/Fdr for spheres (see DnLoadDevice).  Those maps are the whole
    // history-dependent state of a contact, and UpLoadDevice seeds the GPU from them on the way
    // back (see UpLoadDevice).  They are therefore both the right thing to persist and enough
    // to restart from: restoring them and letting the normal upload run resumes the dynamics
    // without a discontinuity.
    //
    // Layout: ONE group holding flat arrays, not one group per pair.  A pair-per-group layout
    // costs ~10 HDF5 dataset headers each, which on a 136k-pair case added over a gigabyte of
    // pure metadata.  The entries are stored as (hash, displacement) parallel arrays with a
    // per-pair count, so the offsets are recovered by prefix sum on load.
    //
    // A contact whose displacement is exactly zero is omitted.  That is lossless because both
    // UpLoadDevice and the force routines treat an absent key exactly like a zero one
    // ("if (FMap.count(p)==0) FMap[p] = OrthoSys::O;").
    // ---------------------------------------------------------------------------------------
    // Pairs that carry state worth saving: friction history, the opt-in contact state, or
    // membership in the active list.  Declared at function scope because the active-list
    // outputs below index the same rows.
    std::set<DEM::CInteracton *> active;
    for (size_t i=0;i<Interactons.Size();i++) active.insert(static_cast<DEM::CInteracton *>(Interactons[i]));
    Array<size_t> keep;
    {
        for (auto it=PairtoCInt.begin(); it!=PairtoCInt.end(); ++it)
        {
            DEM::CInteracton * Ci = it->second;
            if (Ci==NULL) continue;
            bool has = false;
            if (Particles[Ci->I1]->Verts.Size()==1&&Particles[Ci->I2]->Verts.Size()==1)
            {
                DEM::CInteractonSphere * Cis = static_cast<DEM::CInteractonSphere *>(Ci);
                if (norm(Cis->Fdvv)>0.0||norm(Cis->Fdr)>0.0||Cis->InContact||fabs(Cis->PrevDelta)>0.0) has = true;
            }
            else
            {
                has = (Ci->Fdee.size()>0||Ci->Fdvf.size()>0||Ci->Fdfv.size()>0);
            }
            // The active list is what a report and the next step see, so its members stay
            // even when they carry no history yet.
            if (active.count(Ci)>0) has = true;
            if (has) keep.Push(it->first);
        }

        size_t NI = keep.Size();
        data[0] = (int)NI;
        H5LTmake_dataset_int(file_id,"/NInteractons",1,dims,data);

        if (NI>0)
        {
            hid_t gid = H5Gcreate(file_id,"/Interactons", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

            int    * i1v  = new int[NI];
            int    * i2v  = new int[NI];
            int    * isph = new int[NI];
            int    * nee  = new int[NI];
            int    * nvf  = new int[NI];
            int    * nfv  = new int[NI];
            double * fdv  = new double[3*NI];
            double * fdr  = new double[3*NI];
            // Sphere contact state added with the opt-in controls.  Written for every
            // row so the offsets stay aligned with I1/I2/IsSphere; feature rows stay 0.
            double * pdV  = new double[NI];
            int    * incV = new int[NI];
            // The interacton parameters.  These are stored, not recomputed on load, because
            // the library derives them two different ways: CInteracton's constructor uses
            // ReducedValue(...) while CInteracton::UpdateParameters uses 2*ReducedValue(...).
            // A pair created during a run and one refreshed by SetProps therefore differ by a
            // factor of two, so recomputing cannot be trusted to reproduce what the running
            // domain actually had.  Storing them also carries the FricCoeff override, which
            // ResetContacts applies only once, at pair creation.
            double * pKn  = new double[NI];
            double * pKt  = new double[NI];
            double * pGn  = new double[NI];
            double * pGt  = new double[NI];
            double * pMu  = new double[NI];

            // pass 1: counts, so the flat arrays can be sized
            size_t TEE=0,TVF=0,TFV=0;
            for (size_t k=0;k<NI;k++)
            {
                DEM::CInteracton * Ci = PairtoCInt[keep[k]];
                bool sph = (Particles[Ci->I1]->Verts.Size()==1&&Particles[Ci->I2]->Verts.Size()==1);
                isph[k] = sph ? 1 : 0;
                pdV[k] = 0.0; incV[k] = 0;
                nee[k]=nvf[k]=nfv[k]=0;
                if (!sph)
                {
                    for (auto m=Ci->Fdee.begin();m!=Ci->Fdee.end();++m) if (norm(m->second)>0.0) nee[k]++;
                    for (auto m=Ci->Fdvf.begin();m!=Ci->Fdvf.end();++m) if (norm(m->second)>0.0) nvf[k]++;
                    for (auto m=Ci->Fdfv.begin();m!=Ci->Fdfv.end();++m) if (norm(m->second)>0.0) nfv[k]++;
                }
                TEE+=nee[k]; TVF+=nvf[k]; TFV+=nfv[k];
            }

            long   * kEE = TEE ? new long[TEE]     : NULL;
            long   * kVF = TVF ? new long[TVF]     : NULL;
            long   * kFV = TFV ? new long[TFV]     : NULL;
            double * vEE = TEE ? new double[3*TEE] : NULL;
            double * vVF = TVF ? new double[3*TVF] : NULL;
            double * vFV = TFV ? new double[3*TFV] : NULL;

            // pass 2: fill
            size_t cEE=0,cVF=0,cFV=0;
            for (size_t k=0;k<NI;k++)
            {
                DEM::CInteracton * Ci = PairtoCInt[keep[k]];
                i1v[k] = (int)Ci->I1;
                i2v[k] = (int)Ci->I2;
                pKn[k] = Ci->Kn; pKt[k] = Ci->Kt;
                pGn[k] = Ci->Gn; pGt[k] = Ci->Gt; pMu[k] = Ci->Mu;
                if (isph[k])
                {
                    DEM::CInteractonSphere * Cis = static_cast<DEM::CInteractonSphere *>(Ci);
                    fdv[3*k+0]=Cis->Fdvv(0); fdv[3*k+1]=Cis->Fdvv(1); fdv[3*k+2]=Cis->Fdvv(2);
                    fdr[3*k+0]=Cis->Fdr(0);  fdr[3*k+1]=Cis->Fdr(1);  fdr[3*k+2]=Cis->Fdr(2);
                    pdV[k]=Cis->PrevDelta;   incV[k]=(Cis->InContact?1:0);
                }
                else
                {
                    DEM::FrictionMap_t const * maps[3] = {&Ci->Fdee,&Ci->Fdvf,&Ci->Fdfv};
                    long   * kk[3] = {kEE,kVF,kFV};
                    double * vv[3] = {vEE,vVF,vFV};
                    size_t * cc[3] = {&cEE,&cVF,&cFV};
                    for (int im=0;im<3;im++)
                    {
                        for (auto m=maps[im]->begin();m!=maps[im]->end();++m)
                        {
                            if (norm(m->second)<=0.0) continue;
                            kk[im][*cc[im]] = (long)m->first;
                            vv[im][3*(*cc[im])+0] = m->second(0);
                            vv[im][3*(*cc[im])+1] = m->second(1);
                            vv[im][3*(*cc[im])+2] = m->second(2);
                            (*cc[im])++;
                        }
                    }
                }
            }

            hsize_t dN[1]; dN[0]=NI;
            hsize_t dN3[2]; dN3[0]=NI; dN3[1]=3;
            H5LTmake_dataset_int   (gid,"I1",1,dN,i1v);
            H5LTmake_dataset_int   (gid,"I2",1,dN,i2v);
            H5LTmake_dataset_int   (gid,"IsSphere",1,dN,isph);
            H5LTmake_dataset_int   (gid,"n_EE",1,dN,nee);
            H5LTmake_dataset_int   (gid,"n_VF",1,dN,nvf);
            H5LTmake_dataset_int   (gid,"n_FV",1,dN,nfv);
            H5LTmake_dataset_double(gid,"Fdvv",2,dN3,fdv);
            H5LTmake_dataset_double(gid,"Fdr" ,2,dN3,fdr);
            H5LTmake_dataset_double(gid,"PrevDelta",1,dN,pdV);
            H5LTmake_dataset_int   (gid,"InContact",1,dN,incV);
            H5LTmake_dataset_double(gid,"Kn",1,dN,pKn);
            H5LTmake_dataset_double(gid,"Kt",1,dN,pKt);
            H5LTmake_dataset_double(gid,"Gn",1,dN,pGn);
            H5LTmake_dataset_double(gid,"Gt",1,dN,pGt);
            H5LTmake_dataset_double(gid,"Mu",1,dN,pMu);

            if (TEE) { hsize_t dt1[1]; dt1[0]=TEE; hsize_t dt2[2]; dt2[0]=TEE; dt2[1]=3;
                       H5LTmake_dataset_long(gid,"key_EE",1,dt1,kEE);
                       H5LTmake_dataset_double(gid,"val_EE",2,dt2,vEE); }
            if (TVF) { hsize_t dt1[1]; dt1[0]=TVF; hsize_t dt2[2]; dt2[0]=TVF; dt2[1]=3;
                       H5LTmake_dataset_long(gid,"key_VF",1,dt1,kVF);
                       H5LTmake_dataset_double(gid,"val_VF",2,dt2,vVF); }
            if (TFV) { hsize_t dt1[1]; dt1[0]=TFV; hsize_t dt2[2]; dt2[0]=TFV; dt2[1]=3;
                       H5LTmake_dataset_long(gid,"key_FV",1,dt1,kFV);
                       H5LTmake_dataset_double(gid,"val_FV",2,dt2,vFV); }

            delete [] i1v; delete [] i2v; delete [] isph;
            delete [] nee; delete [] nvf; delete [] nfv; delete [] fdv; delete [] fdr;
            delete [] pKn; delete [] pKt; delete [] pGn; delete [] pGt; delete [] pMu;
            delete [] pdV; delete [] incV;
            delete [] kEE; delete [] kVF; delete [] kFV;
            delete [] vEE; delete [] vVF; delete [] vFV;
            H5Gclose(gid);
        }
    }
    // The active contact list with the outputs of the last force evaluation: a report
    // taken right after Load() reads them, and recomputing them would need a force pass.
    {
        size_t const NA = Interactons.Size();
        if (NA>0)
        {
            std::map<DEM::CInteracton *,size_t> row;
            for (size_t k=0;k<keep.Size();k++) row[PairtoCInt[keep[k]]] = k;
            long   * order = new long[NA];
            double * data  = new double[17*NA];
            for (size_t a=0;a<NA;a++)
            {
                DEM::CInteracton * Ci = static_cast<DEM::CInteracton *>(Interactons[a]);
                auto it = row.find(Ci);
                if (it==row.end())
                {
                    delete [] order;
                    delete [] data;
                    throw new Fatal("Save: active contact without a stored record");
                }
                order[a] = (long)it->second;
                double * v = data+17*a;
                for (int c=0;c<3;c++)
                {
                    v[ 0+c]=Ci->Fnet(c);   v[ 3+c]=Ci->Ftnet(c);
                    v[ 6+c]=Ci->Fndpot(c); v[ 9+c]=Ci->Ftdpot(c);
                }
                v[12]=Ci->Epot; v[13]=Ci->dEvis; v[14]=Ci->dEfric;
                v[15]=(double)Ci->Nc; v[16]=Ci->NormalOverlap;
            }
            hsize_t d1[1] = {NA};
            hsize_t d2[2] = {NA,17};
            H5LTmake_dataset_long  (file_id,"/ContactOrder",1,d1,order);
            H5LTmake_dataset_double(file_id,"/ContactData" ,2,d2,data);
            delete [] order; delete [] data;
        }
    }
    SaveRestartState(file_id);
    H5Fflush(file_id,H5F_SCOPE_GLOBAL);
    H5Fclose(file_id);
    //sleep(5);
}

inline void Domain::Load (char const * FileKey)
{

    // Opening the file for reading
    String fn(FileKey);
    fn.append(".hdf5");
    if (!Util::FileExists(fn)) throw new Fatal("File <%s> not found",fn.CStr());
    printf("\n%s--- Loading file %s --------------------------------------------%s\n",TERM_CLR1,fn.CStr(),TERM_RST);
    hid_t file_id;
    file_id = H5Fopen(fn.CStr(), H5F_ACC_RDONLY, H5P_DEFAULT);

    // Number of particles in the domain
    int data[1];
    H5LTread_dataset_int(file_id,"/NP",data);
    size_t NP = data[0];

    // Reading information about periodic BCs
    double perdat[1];
    H5LTread_dataset_double(file_id,"/Xmax",perdat);
    Xmax=perdat[0];
    H5LTread_dataset_double(file_id,"/Xmin",perdat);
    Xmin=perdat[0];
    H5LTread_dataset_double(file_id,"/Ymax",perdat);
    Ymax=perdat[0];
    H5LTread_dataset_double(file_id,"/Ymin",perdat);
    Ymin=perdat[0];
    H5LTread_dataset_double(file_id,"/Zmax",perdat);
    Zmax=perdat[0];
    H5LTread_dataset_double(file_id,"/Zmin",perdat);
    Zmin=perdat[0];

    if (H5LTfind_dataset(file_id,"Time"))
    {
        H5LTread_dataset_double(file_id,"/Time",perdat);
        Time = perdat[0];
    }
    if (H5LTfind_dataset(file_id,"Iter"))
    {
        H5LTread_dataset_int(file_id,"/Iter",data);
        iter = (size_t)data[0];
    }

    // Loading the particles
    for (size_t i=0; i<NP; i++)
    {

        // Creating the string and the group for each particle
        hid_t group_id;
        String par;
        par.Printf("/Particle_%08d",i);
        group_id = H5Gopen(file_id, par.CStr(),H5P_DEFAULT);

        // Finding the particle's position for the domain decomposition
        double X[3];
        H5LTread_dataset_double(group_id,"x",X);


        // Loading the Vertices
        H5LTread_dataset_int(group_id,"n_vertices",data);
        size_t nv = data[0];
        hid_t gv_id;
        gv_id = H5Gopen(group_id,"Verts", H5P_DEFAULT);
        Array<Vec3_t> V;

        for (size_t j=0;j<nv;j++)
        {
            String parv;
            parv.Printf("Verts_%08d",j);
            double cod[3];
            H5LTread_dataset_double(gv_id,parv.CStr(),cod);
            V.Push(Vec3_t(cod[0],cod[1],cod[2]));
        }
        H5Gclose(gv_id);
        
        // Loading the edges
        H5LTread_dataset_int(group_id,"n_edges",data);
        size_t ne = data[0];
        gv_id = H5Gopen(group_id,"Edges", H5P_DEFAULT);
        Array<Array <int> > E;

        for (size_t j=0;j<ne;j++)
        {
            String parv;
            parv.Printf("Edges_%08d",j);
            int cod[2];
            H5LTread_dataset_int(gv_id,parv.CStr(),cod);
            Array<int> Ep(2);
            Ep[0]=cod[0];
            Ep[1]=cod[1];
            E.Push(Ep);
        }
        H5Gclose(gv_id);

        // Loading the faces

        // Number of faces of the particle
        H5LTread_dataset_int(group_id,"n_faces",data);
        size_t nf = data[0];
        gv_id = H5Gopen(group_id,"Faces", H5P_DEFAULT);
        Array<Array <int> > F;
        
        // Faces
        for (size_t j=0;j<nf;j++)
        {
            String parv;
            parv.Printf("Faces_%08d",j);
            hsize_t dim[1];
            H5LTget_dataset_info(gv_id,parv.CStr(),dim,NULL,NULL);
            size_t ns = (size_t)dim[0];
            int co[ns];
            Array<int> Fp(ns);

            H5LTread_dataset_int(gv_id,parv.CStr(),co);
            
            for (size_t k=0;k<ns;k++)
            {
                Fp[k] = co[k];
            }

            F.Push(Fp);

        }
        H5Gclose(gv_id);

        // Number of cylinders
        H5LTread_dataset_int(group_id,"n_cylinders",data);
        size_t nc = data[0];

        Particles.Push (new Particle(-1,V,E,F,OrthoSys::O,OrthoSys::O,0.1,1.0));

        // Loading cylinder data if applicable
        if (nc>0)
        {   
            Vec3_t X0 = 0.5*(*Particles[Particles.Size()-1]->Verts[0] + *Particles[Particles.Size()-1]->Verts[2]);
            Vec3_t X1 = 0.5*(*Particles[Particles.Size()-1]->Verts[3] + *Particles[Particles.Size()-1]->Verts[5]);
            Particles[Particles.Size()-1]->Tori.Push     (new Torus(&X0,Particles[Particles.Size()-1]->Verts[0],Particles[Particles.Size()-1]->Verts[1]));
            Particles[Particles.Size()-1]->Tori.Push     (new Torus(&X1,Particles[Particles.Size()-1]->Verts[3],Particles[Particles.Size()-1]->Verts[4]));
            Particles[Particles.Size()-1]->Cylinders.Push(new Cylinder(Particles[Particles.Size()-1]->Tori[0],Particles[Particles.Size()-1]->Tori[1],Particles[Particles.Size()-1]->Verts[2],Particles[Particles.Size()-1]->Verts[5]));
        }

        // Loading vectorial variables
        Particles[Particles.Size()-1]->x = Vec3_t(X[0],X[1],X[2]);
        double cd[3];
        H5LTread_dataset_double(group_id,"xb",cd);
        Particles[Particles.Size()-1]->xb = Vec3_t(cd[0],cd[1],cd[2]);
        H5LTread_dataset_double(group_id,"v",cd);
        Particles[Particles.Size()-1]->v = Vec3_t(cd[0],cd[1],cd[2]);
        H5LTread_dataset_double(group_id,"w",cd);
        Particles[Particles.Size()-1]->w = Vec3_t(cd[0],cd[1],cd[2]);
        H5LTread_dataset_double(group_id,"wb",cd);
        Particles[Particles.Size()-1]->wb = Vec3_t(cd[0],cd[1],cd[2]);
        H5LTread_dataset_double(group_id,"I",cd);
        Particles[Particles.Size()-1]->I = Vec3_t(cd[0],cd[1],cd[2]);

        double cq[4];
        H5LTread_dataset_double(group_id,"Q",cq);
        Particles[Particles.Size()-1]->Q = Quaternion_t(cq[0],cq[1],cq[2],cq[3]);

        // Fixed external force and torque (see the note in Save).  Guarded so that files written
        // before these datasets existed still load and simply keep the default zero.
        if (H5LTfind_dataset(group_id,"Ff"))
        {
            H5LTread_dataset_double(group_id,"Ff",cd);
            Particles[Particles.Size()-1]->Ff = Vec3_t(cd[0],cd[1],cd[2]);
        }
        if (H5LTfind_dataset(group_id,"Tf"))
        {
            H5LTread_dataset_double(group_id,"Tf",cd);
            Particles[Particles.Size()-1]->Tf = Vec3_t(cd[0],cd[1],cd[2]);
        }
        // Kinematic constraint flags and per-particle state (see the note in Save).
        if (H5LTfind_dataset(group_id,"Flags"))
        {
            int fl[10];
            H5LTread_dataset_int(group_id,"Flags",fl);
            Particle * pp = Particles[Particles.Size()-1];
            pp->vxf=fl[0]!=0; pp->vyf=fl[1]!=0; pp->vzf=fl[2]!=0;
            pp->wxf=fl[3]!=0; pp->wyf=fl[4]!=0; pp->wzf=fl[5]!=0;
            pp->FixFree=fl[6]!=0;
            pp->Eroded =fl[7]!=0;
            pp->Closed =fl[8]!=0;
            pp->Cluster=fl[9];
        }
    
        // Loading the scalar quantities of the particle
        double dat[1];
        H5LTread_dataset_double(group_id,"SR",dat);
        Particles[Particles.Size()-1]->Props.R = dat[0];
        H5LTread_dataset_double(group_id,"Rho",dat);
        Particles[Particles.Size()-1]->Props.rho = dat[0];
        H5LTread_dataset_double(group_id,"m",dat);
        Particles[Particles.Size()-1]->Props.m = dat[0];
        H5LTread_dataset_double(group_id,"V",dat);
        Particles[Particles.Size()-1]->Props.V = dat[0];
        H5LTread_dataset_double(group_id,"Diam",dat);
        Particles[Particles.Size()-1]->Diam = dat[0];
        H5LTread_dataset_double(group_id,"Dmax",dat);
        Particles[Particles.Size()-1]->Dmax = dat[0];
        int datint[1];
        H5LTread_dataset_int(group_id,"Index",datint);
        //Particles[Particles.Size()-1]->Index = datint[0];
        Particles[Particles.Size()-1]->Index = Particles.Size()-1;
        int tag[1];
        H5LTread_dataset_int(group_id,"Tag",tag);
        Particles[Particles.Size()-1]->Tag = tag[0];

        // The saved quaternion and angular velocity are restored above; make
        // the derived rotation caches valid immediately, including for a
        // CUDA build where the upload copies rather than recomputes them.
        Particles[Particles.Size()-1]->UpdateRotCache();
        Particles[Particles.Size()-1]->PropsReady = true;

        // Same reason as in Save: leaving the particle group open keeps the file handle
        // alive past H5Fclose() and a later Save() to this key then fails in H5Fcreate().
        H5Gclose(group_id);
    }


    // ---------------------------------------------------------------------------------------
    // Friction maps (the contact history).  The pairs are recreated here and each one gets its
    // saved history attached, so a domain is ready to continue as soon as Load returns; the
    // ordinary neighbour search later completes the Verlet list around them.  Files written
    // before this feature have no /NInteractons and load exactly as they did before.
    // ---------------------------------------------------------------------------------------
    if (H5LTfind_dataset(file_id,"ContactProps"))
    {
        size_t NPp = Particles.Size();
        double * pr = new double[13*NPp];
        H5LTread_dataset_double(file_id,"/ContactProps",pr);
        for (size_t i=0;i<NPp;i++)
        {
            Particles[i]->Props.Kn   = pr[13*i+0];
            Particles[i]->Props.Kt   = pr[13*i+1];
            Particles[i]->Props.Bn   = pr[13*i+2];
            Particles[i]->Props.Bt   = pr[13*i+3];
            Particles[i]->Props.Bm   = pr[13*i+4];
            Particles[i]->Props.Gn   = pr[13*i+5];
            Particles[i]->Props.Gt   = pr[13*i+6];
            Particles[i]->Props.Gv   = pr[13*i+7];
            Particles[i]->Props.Gm   = pr[13*i+8];
            Particles[i]->Props.Mu   = pr[13*i+9];
            Particles[i]->Props.eps  = pr[13*i+10];
            Particles[i]->Props.Beta = pr[13*i+11];
            Particles[i]->Props.Eta  = pr[13*i+12];
        }
        delete [] pr;
    }

    size_t ncreated = 0;
    if (H5LTfind_dataset(file_id,"NInteractons"))
    {
        H5LTread_dataset_int(file_id,"/NInteractons",data);
        size_t NI = data[0];
        if (NI>0)
        {
            hid_t gid = H5Gopen(file_id,"/Interactons", H5P_DEFAULT);

            int * i1v  = new int[NI];
            int * i2v  = new int[NI];
            int * isph = new int[NI];
            int * nee  = new int[NI];
            int * nvf  = new int[NI];
            int * nfv  = new int[NI];
            H5LTread_dataset_int(gid,"I1",i1v);
            H5LTread_dataset_int(gid,"I2",i2v);
            H5LTread_dataset_int(gid,"IsSphere",isph);
            H5LTread_dataset_int(gid,"n_EE",nee);
            H5LTread_dataset_int(gid,"n_VF",nvf);
            H5LTread_dataset_int(gid,"n_FV",nfv);

            double * fdv = new double[3*NI];
            double * fdr = new double[3*NI];
            H5LTread_dataset_double(gid,"Fdvv",fdv);
            H5LTread_dataset_double(gid,"Fdr" ,fdr);
            double * pdv  = NULL;
            int    * incv = NULL;
            if (H5LTfind_dataset(gid,"PrevDelta")>0 && H5LTfind_dataset(gid,"InContact")>0)
            {
                pdv  = new double[NI];
                incv = new int[NI];
                H5LTread_dataset_double(gid,"PrevDelta",pdv);
                H5LTread_dataset_int   (gid,"InContact",incv);
            }

            size_t TEE=0,TVF=0,TFV=0;
            for (size_t k=0;k<NI;k++) { TEE+=nee[k]; TVF+=nvf[k]; TFV+=nfv[k]; }

            long   * kk[3] = {NULL,NULL,NULL};
            double * vv[3] = {NULL,NULL,NULL};
            char const * kn[3] = {"key_EE","key_VF","key_FV"};
            char const * vn[3] = {"val_EE","val_VF","val_FV"};
            size_t tot[3] = {TEE,TVF,TFV};
            for (int im=0;im<3;im++)
            {
                if (tot[im]==0) continue;
                kk[im] = new long[tot[im]];
                vv[im] = new double[3*tot[im]];
                H5LTread_dataset_long  (gid,kn[im],kk[im]);
                H5LTread_dataset_double(gid,vn[im],vv[im]);
            }

            // Build the interaction pairs straight from the file, each one carrying its saved
            // history.  Load therefore leaves the domain with a usable PairtoCInt instead of
            // an empty one that only fills in later if Solve() happens to call UpdateContacts().
            //
            // This composes with the normal contact search rather than duplicating it:
            // UpdateLinkedCells() looks at every pair within the Verlet distance, skips the
            // ones already in PairtoCInt, and only creates the missing ones.  So the pairs
            // restored here are kept, everything else the neighbourhood needs is added, and
            // nothing is built twice.  UpdateContacts() on a pair resets only its contact
            // lists (Lee/Lvf/...), never the friction maps, so the restored history survives
            // the rebuild untouched.
            // Read the parameters back.  H5LTfind_dataset wants the BARE name while the
            // H5LTread_dataset_* family wants the absolute path -- mixing them up makes find
            // silently return 0, which is exactly the trap that hid this for a while.
            double * lKn = NULL; double * lKt = NULL; double * lGn = NULL; double * lGt = NULL; double * lMu = NULL;
            bool have_params = (H5LTfind_dataset(gid,"Kn")>0);
            if (have_params)
            {
                lKn = new double[NI]; lKt = new double[NI]; lGn = new double[NI];
                lGt = new double[NI]; lMu = new double[NI];
                H5LTread_dataset_double(gid,"Kn",lKn);
                H5LTread_dataset_double(gid,"Kt",lKt);
                H5LTread_dataset_double(gid,"Gn",lGn);
                H5LTread_dataset_double(gid,"Gt",lGt);
                H5LTread_dataset_double(gid,"Mu",lMu);
            }

            size_t cur[3] = {0,0,0};
            for (size_t k=0;k<NI;k++)
            {
                size_t I1 = (size_t)i1v[k];
                size_t I2 = (size_t)i2v[k];
                bool sph = (isph[k]!=0);
                size_t hash = HashFunction(I1,I2);

                DEM::CInteracton * Ci = NULL;
                auto it = PairtoCInt.find(hash);
                if (it!=PairtoCInt.end()) Ci = it->second;
                // if a pair is already present but of the other kind, replace it
                if (Ci!=NULL && ((dynamic_cast<DEM::CInteractonSphere*>(Ci)!=NULL)!=sph))
                {
                    delete Ci;
                    PairtoCInt.erase(hash);
                    Ci = NULL;
                }
                if (Ci==NULL)
                {
                    if (sph) Ci = new DEM::CInteractonSphere(Particles[I1],Particles[I2],ContactLaw);
                    else     Ci = new DEM::CInteracton      (Particles[I1],Particles[I2],ContactLaw);
                    Ci->I1 = I1;
                    Ci->I2 = I2;
                    PairtoCInt[hash] = Ci;
                    ncreated++;
                }

                if (sph)
                {
                    DEM::CInteractonSphere * Cis = static_cast<DEM::CInteractonSphere *>(Ci);
                    Cis->Fdvv = Vec3_t(fdv[3*k+0],fdv[3*k+1],fdv[3*k+2]);
                    Cis->Fdr  = Vec3_t(fdr[3*k+0],fdr[3*k+1],fdr[3*k+2]);
                    if (pdv!=NULL) { Cis->PrevDelta = pdv[k]; Cis->InContact = (incv[k]!=0); }
                }
                else
                {
                    int nn[3] = {nee[k],nvf[k],nfv[k]};
                    DEM::FrictionMap_t * maps[3] = {&Ci->Fdee,&Ci->Fdvf,&Ci->Fdfv};
                    for (int im=0;im<3;im++)
                    {
                        for (int c=0;c<nn[im];c++)
                        {
                            size_t q = cur[im]+c;
                            (*maps[im])[(size_t)kk[im][q]] = Vec3_t(vv[im][3*q+0],vv[im][3*q+1],vv[im][3*q+2]);
                        }
                        cur[im] += nn[im];
                    }
                }

                // authoritative when present; see the note in Save
                if (have_params)
                {
                    Ci->Kn = lKn[k]; Ci->Kt = lKt[k];
                    Ci->Gn = lGn[k]; Ci->Gt = lGt[k]; Ci->Mu = lMu[k];
                }
            }
            // Refresh the parameters only for files written before they were stored.  When
            // they are present they are authoritative: recomputing would overwrite them with
            // UpdateParameters' 2*ReducedValue(...), which is not what the run was using.
            if (!have_params)
                for (auto it=PairtoCInt.begin();it!=PairtoCInt.end();++it)
                    it->second->UpdateParameters(ContactLaw);

            // Restore the per-tag-pair friction overrides and apply them.  This has to happen
            // here: ResetContacts applies FricCoeff only to pairs it creates itself, and every
            // restored pair already exists, so it would skip all of them -- and it must come
            // AFTER UpdateParameters, which is what would otherwise overwrite Mu.
            if (H5LTfind_dataset(file_id,"FricCoeffTag1"))
            {
                hsize_t nf = 0;
                H5LTget_dataset_info(file_id,"FricCoeffTag1",&nf,NULL,NULL);
                if (nf>0)
                {
                    int    * ft1 = new int   [nf];
                    int    * ft2 = new int   [nf];
                    double * fm  = new double[nf];
                    H5LTread_dataset_int   (file_id,"/FricCoeffTag1",ft1);
                    H5LTread_dataset_int   (file_id,"/FricCoeffTag2",ft2);
                    H5LTread_dataset_double(file_id,"/FricCoeffMu"  ,fm );
                    FricCoeff.clear();
                    for (hsize_t k=0;k<nf;k++) FricCoeff[std::pair<int,int>(ft1[k],ft2[k])] = fm[k];
                    for (auto it=PairtoCInt.begin();it!=PairtoCInt.end();++it)
                    {
                        std::pair<int,int> pt (Particles[it->second->I1]->Tag,Particles[it->second->I2]->Tag);
                        if (FricCoeff.count(pt)==1) it->second->Mu = FricCoeff[pt];
                    }
                    printf("%s  Restored %llu per-tag friction coefficient override(s)%s\n",TERM_CLR2,(unsigned long long)nf,TERM_RST);
                    delete [] ft1; delete [] ft2; delete [] fm;
                }
            }

            delete [] i1v; delete [] i2v; delete [] isph;
            delete [] nee; delete [] nvf; delete [] nfv; delete [] fdv; delete [] fdr;
            delete [] pdv; delete [] incv;
            for (int im=0;im<3;im++) { delete [] kk[im]; delete [] vv[im]; }
            delete [] lKn; delete [] lKt; delete [] lGn; delete [] lGt; delete [] lMu;
            H5Gclose(gid);
        }
        printf("%s  Loaded friction maps for %zu interactions (%zu contact pairs created)%s\n",TERM_CLR2,NI,ncreated,TERM_RST);
    }

    // A loaded domain holds a complete and valid state, so it IS initialised.  Saying so is
    // what keeps the restored xb intact: with Initialized==false the first Solve() would run
    // Initialize()'s first-time branch and call InitializeVelocity() on every particle, which
    // overwrites xb with x-v*dt.
    //
    // Both expressions are the Verlet reference, but for different situations.  Particle::
    // Translate() computes v from the OLD xb and only then advances it:
    //     xa = 2*x - xb + a*dt*dt;  v = 0.5*(xa - xb)/dt;  xb = x;  x = xa;
    // so after a finished step xb = x - v*dt - 0.5*a*dt*dt.  InitializeVelocity()'s x-v*dt is
    // the reference for a particle about to take its FIRST step; for one resuming a finished
    // step it is short by the 0.5*a*dt*dt term.  That is small, but it is real, and applying
    // it would make a reloaded run take a slightly different first step from the run it was
    // saved from.  Not touching xb is what makes the round trip exact.
    //
    // A loaded domain is already initialised: do not reinitialize its particles or xb.
    // Particles added AFTER a load are therefore NOT initialized by the next Solve();
    // the caller must call InitializeVelocity() after adding/repositioning one.
    Initialized = true;

    // FreePar, NoFreePar and Particle::Index are derived state.  Solve() rebuilds
    // them after Initialize(), so a normal Load()-then-Solve() sequence does not
    // need them here.  Code that inspects or extends a loaded domain before the
    // first Solve() must rebuild the partition itself.

    // The active contact list with the outputs of the last force evaluation, so a report
    // taken right after Load() matches the saved state.
    if (H5LTfind_dataset(file_id,"ContactOrder")>0 && H5LTfind_dataset(file_id,"ContactData")>0)
    {
        hsize_t NA = 0;
        H5LTget_dataset_info(file_id,"ContactOrder",&NA,NULL,NULL);
        if (NA>0)
        {
            long   * order = new long[NA];
            double * data  = new double[17*NA];
            H5LTread_dataset_long  (file_id,"/ContactOrder",order);
            H5LTread_dataset_double(file_id,"/ContactData" ,data);
            // Rebuild the active list in the saved order from the restored pairs.
            std::map<size_t,DEM::CInteracton *> byindex;
            size_t k = 0;
            for (auto it=PairtoCInt.begin();it!=PairtoCInt.end();++it,++k) byindex[k] = it->second;
            Interactons.Clear();
            for (hsize_t a=0;a<NA;a++)
            {
                auto it = byindex.find((size_t)order[a]);
                if (it==byindex.end()) throw new Fatal("Load: contact order index out of range");
                DEM::CInteracton * Ci = it->second;
                double const * v = data+17*a;
                for (int c=0;c<3;c++)
                {
                    Ci->Fnet(c)=v[0+c];   Ci->Ftnet(c)=v[3+c];
                    Ci->Fndpot(c)=v[6+c]; Ci->Ftdpot(c)=v[9+c];
                }
                Ci->Epot=v[12]; Ci->dEvis=v[13]; Ci->dEfric=v[14];
                Ci->Nc=(unsigned int)v[15]; Ci->NormalOverlap=v[16];
                Interactons.Push(Ci);
            }
            delete [] order; delete [] data;
        }
    }

    // Restart state (timestep, options, lifetime ids, dissipation accounting) sits next
    // to the particle dump when Save() wrote it.  A legacy file has none, and then the
    // accounting starts fresh exactly as it always did.
    if (H5LTfind_dataset(file_id,"RestartVersion")>0) LoadRestartState(file_id);
    else { Evis = 0.0; Efric = 0.0; Wext = 0.0; }

    H5Fclose(file_id);
    printf("\n%s--- Done --------------------------------------------%s\n",TERM_CLR2,TERM_RST);
}

inline void Domain::BoundingBox(Vec3_t & minX, Vec3_t & maxX)
{
    if (Particles.Size()==0) throw new Fatal("DEM::Domain::BoundingBox: There are no particles to build the bounding box");
    //minX = Vec3_t(Particles[0]->MinX(), Particles[0]->MinY(), Particles[0]->MinZ());
    //maxX = Vec3_t(Particles[0]->MaxX(), Particles[0]->MaxY(), Particles[0]->MaxZ());
    minX = Vec3_t( 1.6e308, 1.6e308, 1.6e308);
    maxX = Vec3_t(-1.6e308,-1.6e308,-1.6e308);
    for (size_t i=0; i<Particles.Size(); i++)
    {
        if (minX(0)>Particles[i]->MinX()&&Particles[i]->IsFree()) minX(0) = Particles[i]->MinX();
        if (minX(1)>Particles[i]->MinY()&&Particles[i]->IsFree()) minX(1) = Particles[i]->MinY();
        if (minX(2)>Particles[i]->MinZ()&&Particles[i]->IsFree()) minX(2) = Particles[i]->MinZ();
        if (maxX(0)<Particles[i]->MaxX()&&Particles[i]->IsFree()) maxX(0) = Particles[i]->MaxX();
        if (maxX(1)<Particles[i]->MaxY()&&Particles[i]->IsFree()) maxX(1) = Particles[i]->MaxY();
        if (maxX(2)<Particles[i]->MaxZ()&&Particles[i]->IsFree()) maxX(2) = Particles[i]->MaxZ();
    }
    if (Xmax-Xmin>1.0e-12)
    {
        minX(0) = Xmin;
        maxX(0) = Xmax;
    }
    if (Ymax-Ymin>1.0e-12)
    {
        minX(1) = Ymin;
        maxX(1) = Ymax;
    }
    if (Zmax-Zmin>1.0e-12)
    {
        minX(2) = Zmin;
        maxX(2) = Zmax;
    }
}

inline void Domain::BoundingBoxTag(Vec3_t & minX, Vec3_t & maxX, int Tag)
{
    if (Particles.Size()==0) throw new Fatal("DEM::Domain::BoundingBox: There are no particles to build the bounding box");
    //minX = Vec3_t(Particles[0]->MinX(), Particles[0]->MinY(), Particles[0]->MinZ());
    //maxX = Vec3_t(Particles[0]->MaxX(), Particles[0]->MaxY(), Particles[0]->MaxZ());
    minX = Vec3_t( 1.6e308, 1.6e308, 1.6e308);
    maxX = Vec3_t(-1.6e308,-1.6e308,-1.6e308);
    for (size_t i=0; i<Particles.Size(); i++)
    {
        if (minX(0)>Particles[i]->MinX()&&Particles[i]->Tag==Tag) minX(0) = Particles[i]->MinX();
        if (minX(1)>Particles[i]->MinY()&&Particles[i]->Tag==Tag) minX(1) = Particles[i]->MinY();
        if (minX(2)>Particles[i]->MinZ()&&Particles[i]->Tag==Tag) minX(2) = Particles[i]->MinZ();
        if (maxX(0)<Particles[i]->MaxX()&&Particles[i]->Tag==Tag) maxX(0) = Particles[i]->MaxX();
        if (maxX(1)<Particles[i]->MaxY()&&Particles[i]->Tag==Tag) maxX(1) = Particles[i]->MaxY();
        if (maxX(2)<Particles[i]->MaxZ()&&Particles[i]->Tag==Tag) maxX(2) = Particles[i]->MaxZ();
    }
    if (Xmax-Xmin>1.0e-12)
    {
        minX(0) = Xmin;
        maxX(0) = Xmax;
    }
    if (Ymax-Ymin>1.0e-12)
    {
        minX(1) = Ymin;
        maxX(1) = Ymax;
    }
    if (Zmax-Zmin>1.0e-12)
    {
        minX(2) = Zmin;
        maxX(2) = Zmax;
    }
}

inline void Domain::BoundingBoxAll(Vec3_t & minX, Vec3_t & maxX)
{
    if (Particles.Size()==0) throw new Fatal("DEM::Domain::BoundingBox: There are no particles to build the bounding box");
    minX = Vec3_t(Particles[0]->MinX(), Particles[0]->MinY(), Particles[0]->MinZ());
    maxX = Vec3_t(Particles[0]->MaxX(), Particles[0]->MaxY(), Particles[0]->MaxZ());
    for (size_t i=1; i<Particles.Size(); i++)
    {
        if (minX(0)>Particles[i]->MinX()) minX(0) = Particles[i]->MinX();
        if (minX(1)>Particles[i]->MinY()) minX(1) = Particles[i]->MinY();
        if (minX(2)>Particles[i]->MinZ()) minX(2) = Particles[i]->MinZ();
        if (maxX(0)<Particles[i]->MaxX()) maxX(0) = Particles[i]->MaxX();
        if (maxX(1)<Particles[i]->MaxY()) maxX(1) = Particles[i]->MaxY();
        if (maxX(2)<Particles[i]->MaxZ()) maxX(2) = Particles[i]->MaxZ();
    }
    if (Xmax-Xmin>1.0e-12)
    {
        minX(0) = Xmin;
        maxX(0) = Xmax;
    }
    if (Ymax-Ymin>1.0e-12)
    {
        minX(1) = Ymin;
        maxX(1) = Ymax;
    }
    if (Zmax-Zmin>1.0e-12)
    {
        minX(2) = Zmin;
        maxX(2) = Zmax;
    }
}

inline void Domain::Center(Vec3_t C)
{
    Vec3_t minX,maxX;
    BoundingBox(minX,maxX);
    Vec3_t Transport(-0.5*(maxX+minX));
    Transport += C;
    for (size_t i=0; i<Particles.Size(); i++) Particles[i]->Translate(Transport);
}

inline void Domain::ClearInteractons()
{
    // delete old interactors
    for (size_t i=0; i<BInteractons.Size(); ++i)
    {
        if (BInteractons[i]!=NULL) delete BInteractons[i];
    }
    BInteractons.Resize(0);
    Interactons.Resize(0);

    PairtoCInt.clear();
}

inline void Domain::ResetInteractons()
{
    // delete old interactors
    for (auto it=PairtoCInt.begin();it!=PairtoCInt.end();++it)
    {
        if (it->second!=NULL) delete it->second;
    }

    // new interactors
    PairtoCInt.clear();
    for (size_t i=0; i<Particles.Size()-1; i++)
    {
        bool pi_has_vf = !Particles[i]->IsFree();
        for (size_t j=i+1; j<Particles.Size(); j++)
        {
            bool pj_has_vf = !Particles[j]->IsFree();


            // if both particles have any component specified or they are far away, don't create any intereactor
            bool close = (Distance(Particles[i]->x,Particles[j]->x)<=Particles[i]->Dmax+Particles[j]->Dmax+2*Alpha);
            if ((pi_has_vf && pj_has_vf) || !close ) continue;
            size_t hash = HashFunction(i,j);
            //Listofpairs.insert(hash);

            // if both particles are spheres (just one vertex)
            if (Particles[i]->Verts.Size()==1 && Particles[j]->Verts.Size()==1)
            {
                PairtoCInt[hash] = new CInteractonSphere(Particles[i],Particles[j],ContactLaw);
            }

            // normal particles
            else
            {
                PairtoCInt[hash] = new CInteracton(Particles[i],Particles[j],ContactLaw);
            }

            std::pair<int,int> p (Particles[i]->Tag,Particles[j]->Tag);
            if (FricCoeff.count(p)==1)
            {
                PairtoCInt[hash]->Mu = FricCoeff[p];
            }
        }
    }
}
inline void Domain::ResetDisplacements()
{
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0;i<Nproc;i++)
    {
        MTD[i].Dmx = 0.0;
        MTD[i].LLC.Resize(0);
    }
    bool px = (Xmax-Xmin)>Alpha;
    bool py = (Ymax-Ymin)>Alpha;
    bool pz = (Zmax-Zmin)>Alpha;

    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0;i<Particles.Size();i++)
    {
        if(Particles[i]->IsFree())
        {
            // ------ do periodic wrap FIRST ------
            if (px && Particles[i]->x(0) >= Xmax) Particles[i]->Translate(Vec3_t(Xmin-Xmax,0.0,0.0));
            if (px && Particles[i]->x(0) <  Xmin) Particles[i]->Translate(Vec3_t(Xmax-Xmin,0.0,0.0));
            if (py && Particles[i]->x(1) >= Ymax) Particles[i]->Translate(Vec3_t(0.0,Ymin-Ymax,0.0));
            if (py && Particles[i]->x(1) <  Ymin) Particles[i]->Translate(Vec3_t(0.0,Ymax-Ymin,0.0));
            if (pz && Particles[i]->x(2) >= Zmax) Particles[i]->Translate(Vec3_t(0.0,0.0,Zmin-Zmax));
            if (pz && Particles[i]->x(2) <  Zmin) Particles[i]->Translate(Vec3_t(0.0,0.0,Zmax-Zmin));

            // ------ NOW store reference vertices ------
            Particles[i]->ResetDisplacements();

            // linked cell placement
            iVec3_t idx;
            idx(0) = floor((Particles[i]->x(0)-LCxmin(0))/DxLC(0));
            idx(1) = floor((Particles[i]->x(1)-LCxmin(1))/DxLC(1));
            idx(2) = floor((Particles[i]->x(2)-LCxmin(2))/DxLC(2));
            MTD[omp_get_thread_num()].LLC.Push(std::make_pair(idx,i));
        }
        else
        {
            // non‑free particles never wrapped
            Particles[i]->ResetDisplacements();
        }
    }
    for (size_t i=0;i<Nproc;i++)
    {
        for (size_t j=0;j<MTD[i].LLC.Size();j++)
        {
            size_t idx = Pt2idx(MTD[i].LLC[j].first,LCellDim);
            LinkedCell[idx].Push(MTD[i].LLC[j].second);
        }
    }
}


inline void Domain::UpdateLinkedCells()
{
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0;i<Nproc;i++)
    {
        MTD[i].LPP.Resize(0);
    }
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0;i<FreePar.Size()  ;i++)
    for (size_t j=0;j<NoFreePar.Size();j++)
    {
        size_t i1 = std::min(FreePar[i],NoFreePar[j]);
        size_t i2 = std::max(FreePar[i],NoFreePar[j]);
        MTD[omp_get_thread_num()].LPP.Push(std::make_pair(i1,i2));
    }
    bool px = (Xmax-Xmin)>1.0e-12;
    bool py = (Ymax-Ymin)>1.0e-12;
    bool pz = (Zmax-Zmin)>1.0e-12;
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t idx=0;idx<LinkedCell.Size();idx++)
    {
        if (LinkedCell[idx].Size()==0) continue;
        iVec3_t index;
        idx2Pt(idx,index,LCellDim);
        for (size_t n=0  ;n<LinkedCell[idx].Size()-1;n++)
        {
            //std::cout << LinkedCell[idx][n] << " ";
            for (size_t m=n+1;m<LinkedCell[idx].Size()  ;m++)
            {
                size_t i1 = std::min(LinkedCell[idx][n],LinkedCell[idx][m]);
                size_t i2 = std::max(LinkedCell[idx][n],LinkedCell[idx][m]);
                MTD[omp_get_thread_num()].LPP.Push(std::make_pair(i1,i2));
            }
        }
        //std::cout << std::endl;
        int i = index(0);
        int j = index(1);
        int k = index(2);
        std::unordered_set<size_t> UniqueLC;
        for (int knb=(pz ? k-1 : std::max(0,k-1));knb<=(pz ? k+1 : std::min(k+1,(int)LCellDim(2)));knb++)
        for (int jnb=(py ? j-1 : std::max(0,j-1));jnb<=(py ? j+1 : std::min(j+1,(int)LCellDim(1)));jnb++)
        for (int inb=(px ? i-1 : std::max(0,i-1));inb<=(px ? i+1 : std::min(i+1,(int)LCellDim(0)));inb++)
        {
            size_t ix = (inb+(int)LCellDim(0))%LCellDim(0);
            size_t iy = (jnb+(int)LCellDim(1))%LCellDim(1);
            size_t iz = (knb+(int)LCellDim(2))%LCellDim(2);
            iVec3_t Ptnb(ix,iy,iz);
            size_t idxnb = Pt2idx(Ptnb,LCellDim);
            if (UniqueLC.count(idxnb)!=0) continue;
            UniqueLC.insert(idxnb);
            if (idxnb>idx)
            {
                for (size_t n=0;n<LinkedCell[idx].Size()  ;n++)
                {
                    for (size_t m=0;m<LinkedCell[idxnb].Size()  ;m++)
                    {
                        size_t i1 = std::min(LinkedCell[idx  ][n],LinkedCell[idxnb][m]);
                        size_t i2 = std::max(LinkedCell[idx  ][n],LinkedCell[idxnb][m]);
                        MTD[omp_get_thread_num()].LPP.Push(std::make_pair(i1,i2));
                    }
                }
            }
        }
    }
    size_t Npp = 0;
    for (size_t i=0;i<Nproc;i++)
    {
        Npp += MTD[i].LPP.Size();
    }
    ListPosPairs.Resize(Npp);
    size_t idx = 0;
    for (size_t i=0;i<Nproc;i++)
    {
        for (size_t j=0;j<MTD[i].LPP.Size();j++)
        {
            ListPosPairs[idx] = MTD[i].LPP[j];
            idx++;
        }
    }
}

inline double Domain::MaxDisplacement()
{
    double md = 0.0;
    for (size_t i=0; i<Particles.Size(); i++)
    {
        double mpd = Particles[i]->MaxDisplacement();
        if (mpd > md) md = mpd;
    }
    return md;
}

inline double Domain::MaxDim()
{
    double md = 0.0;
    for (size_t i=0; i<Particles.Size(); i++)
    {  
        if (!Particles[i]->IsFree()) continue;
        double mpd = Particles[i]->Dmax;
        if (mpd > md) md = mpd;
    }
    return md;
}

inline void Domain::ResetContacts()
{   
    //std::cout << "1" << std::endl;
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0;i<Nproc;i++)
    {
        MTD[i].LC.Resize(0);
        MTD[i].LCE.Resize(0);
        MTD[i].LCI.Resize(0);
        MTD[i].CLCI.Resize(0);
        MTD[i].LCB.Resize(0);
    }
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t n=0;n<ListPosPairs.Size();n++)
    {
        size_t i = ListPosPairs[n].first;
        size_t j = ListPosPairs[n].second;
        bool pi_has_vf = !Particles[i]->IsFree();
        bool pj_has_vf = !Particles[j]->IsFree();
        bool close = (Distance(Particles[i]->x,Particles[j]->x,Per)<=Particles[i]->Dmax+Particles[j]->Dmax+2.0*Alpha);
        if ((pi_has_vf && pj_has_vf) || !close) continue;
        MTD[omp_get_thread_num()].CLCI.Push(std::make_pair(i,j));
        size_t hash = HashFunction(i,j);
        if (PairtoCInt.count(hash)!=0) continue;
        MTD[omp_get_thread_num()].LC.Push(std::make_pair(i,j));
    }

    //std::cout << "2" << std::endl;
    Array<std::pair<size_t,size_t> > CPairs;
    for (size_t i=0;i<Nproc;i++)
    {
        for (size_t j=0;j<MTD[i].LC.Size();j++)
        {
            size_t n = MTD[i].LC[j].first;
            size_t m = MTD[i].LC[j].second;
            size_t hash = HashFunction(n,m);
            if (Particles[n]->Verts.Size()==1 && Particles[m]->Verts.Size()==1)
            {
                if (!MostlySpheres || ContactLaw==1) PairtoCInt[hash] = new CInteractonSphere(Particles[n],Particles[m],ContactLaw);
            }
            else
            {
                PairtoCInt[hash] = new CInteracton(Particles[n],Particles[m],ContactLaw);
            }
            std::pair<int,int> p (Particles[n]->Tag,Particles[m]->Tag);
            if (FricCoeff.count(p)==1)
            {
                PairtoCInt[hash]->Mu = FricCoeff[p];                    
            }
        }
        for (size_t j=0;j<MTD[i].CLCI.Size();j++)
        {
            size_t n = MTD[i].CLCI[j].first;
            size_t m = MTD[i].CLCI[j].second;
            CPairs.Push(std::make_pair(n,m));
        }
    }

    //std::cout << "3" << std::endl;
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t n=0;n<CPairs.Size();n++)
    {
        size_t i = CPairs[n].first;
        size_t j = CPairs[n].second;
        size_t hash = HashFunction(i,j);
        if(PairtoCInt[hash]->UpdateContacts(Alpha,Per,iter)) MTD[omp_get_thread_num()].LCI.Push(PairtoCInt[hash]);
    }

    //std::cout << "4" << std::endl;
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t n=0;n<BInteractons.Size();n++)
    {
        if(BInteractons[n]->UpdateContacts(Alpha,Per)) MTD[omp_get_thread_num()].LCB.Push(n);
    }
     
    //std::cout << "5" << std::endl;
    Interactons.Resize(0);
    std::unordered_set<size_t> UniquePair;
    for (size_t i=0;i<Nproc;i++)
    {
        for (size_t j=0;j<MTD[i].LCI.Size();j++)
        {
            Interactons.Push(MTD[i].LCI[j]);
            size_t n = Interactons[Interactons.Size()-1]->I1;
            size_t m = Interactons[Interactons.Size()-1]->I2;
            size_t hash = HashFunction(n,m);
            UniquePair.insert(hash);
        }
        for (size_t j=0;j<MTD[i].LCB.Size();j++)
        {
            Interactons.Push(BInteractons[MTD[i].LCB[j]]);
        }
    }

    //std::cout << "6" << std::endl;
    //Erasing old interactions
    for (auto it=PairtoCInt.begin();it!=PairtoCInt.end();)
    {
        size_t hash = it->first;
        if (UniquePair.count(hash)==0)
        {
            delete it->second;
            it = PairtoCInt.erase(it);
        }
        else
        {
            ++it;
        }
    }
    //std::cout << "7" << std::endl;

}


inline void Domain::UpdateContacts()
{
    // Particle-level rotation caches are used by the interaction force path.
    // Refresh them here as well as in Particle::Rotate so that the first force
    // evaluation and direct UpdateContacts/CalcForce calls see current w and Q.
    // This runs on the host for both CPU and CUDA builds: the CUDA upload
    // copies these fields, and a loaded domain has restored Q/w directly.
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t i=0; i<Particles.Size(); ++i)
    {
        Particles[i]->UpdateRotCacheIfChanged();
    }
    ContactDispGlobal() = 0.0;
    LinkedCell.Resize(0);

    if (FreePar.Size()!=0)
    {
        BoundingBox(LCxmin,LCxmax);
        LCellDim(0) = (LCxmax(0) - LCxmin(0))/(2.0*Beta*MaxDmax);
        LCellDim(1) = (LCxmax(1) - LCxmin(1))/(2.0*Beta*MaxDmax);
        LCellDim(2) = (LCxmax(2) - LCxmin(2))/(2.0*Beta*MaxDmax);
        if(LCellDim(0)==0) LCellDim(0) = 1;
        if(LCellDim(1)==0) LCellDim(1) = 1;
        if(LCellDim(2)==0) LCellDim(2) = 1;
        DxLC    (0) = (LCxmax(0) - LCxmin(0))/LCellDim(0);
        DxLC    (1) = (LCxmax(1) - LCxmin(1))/LCellDim(1);
        DxLC    (2) = (LCxmax(2) - LCxmin(2))/LCellDim(2);

        LinkedCell.Resize(LCellDim(0)*LCellDim(1)*LCellDim(2));
    }

    ResetDisplacements();

    UpdateLinkedCells();

    ResetContacts();
}

inline void Domain::CalcForceSphere(double dt)
{
    if (dt<0.0) dt=Dt;
    size_t sphereCoulombMode = SphereCoulombMode;
    if (sphereCoulombMode > 3) sphereCoulombMode = 0;
    bool sphereTensileCutoff = SphereTensileCutoff;
    bool sphereFirstContactCorrection = SphereFirstContactCorrection;

    //std::cout << "Pairs size = " << ListPosPairs.Size() << std::endl;
    //std::set<std::pair<Particle *,Particle *> >::iterator it;
#ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
#endif
    //for (it=Listofpairs.begin();it!=Listofpairs.end();++it)
    for (size_t np=0;np<ListPosPairs.size();np++)
    {
        //std::cout << "1" << std::endl;
        size_t i = ListPosPairs[np].first;
        size_t j = ListPosPairs[np].second;
        //std::cout << i << " " << j << std::endl;
        DEM::Particle * P1 = Particles[i];
        DEM::Particle * P2 = Particles[j];
        //DEM::Particle * P1 = it->first;
        //DEM::Particle * P2 = it->second;
        //size_t i = P1->Index;
        //size_t j = P2->Index;
        bool pi = (P1->Verts.Size()==1);
        bool pj = (P2->Verts.Size()==1);
        //bool close = (Distance(P1->x,P2->x)<=P1->Dmax+P2->Dmax+2*Alpha);
        if (!(pi&&pj)) continue;
        //std::cout << i << " " << j << std::endl;

        Vec3_t xi = P1->x;
        Vec3_t xf = P2->x;
        double dist = norm(P1->x - P2->x);
        double delta = P1->Props.R + P2->Props.R - dist;
        size_t p = HashFunction(i,j);
        if (delta<=0.0 && sphereFirstContactCorrection)
        {
            FricSpheres.erase(p);
        }
        double prevDelta = 0.0;
        if (sphereFirstContactCorrection)
        {
            auto prevIt = PrevSphereDelta.find(p);
            if (prevIt != PrevSphereDelta.end()) prevDelta = prevIt->second;
            PrevSphereDelta[p] = delta;
        }

        if (delta>0)
        {
            //std::cout << "2" << std::endl;
            Vec3_t n = (xf-xi)/dist;
            Vec3_t x = xi+n*((P1->Props.R*P1->Props.R-P2->Props.R*P2->Props.R+dist*dist)/(2*dist));
            Vec3_t t1,t2,x1,x2;
            Rotation(P1->w,P1->Q,t1);
            Rotation(P2->w,P2->Q,t2);
            x1 = x - P1->x;
            x2 = x - P2->x;
            Vec3_t vrel = -((P2->v-P1->v)+cross(t2,x2)-cross(t1,x1));
            Vec3_t vt = vrel - dot(n,vrel)*n;

            double Kn = ReducedValue(P1->Props.Kn,P2->Props.Kn);
            double Kt = 2*ReducedValue(P1->Props.Kt,P2->Props.Kt);
            double me = ReducedValue(P1->Props.m ,P2->Props.m );
            double Gn = 2*ReducedValue(P1->Props.Gn,P2->Props.Gn);
            double Gt = 2*ReducedValue(P1->Props.Gt,P2->Props.Gt);
            double beta = 2*ReducedValue(P1->Props.Beta,P2->Props.Beta);
            double eta  = 2*ReducedValue(P1->Props.Eta,P2->Props.Eta);
            //double Bn   = 2*ReducedValue(P1->Props.Bn,P2->Props.Bn);
            //double Bt   = 2*ReducedValue(P1->Props.Bt,P2->Props.Bt);
            //double eps  = 2*ReducedValue(P1->Props.eps,P2->Props.eps);
            double Mu;

            if (P1->Props.Mu>1.0e-12&&P2->Props.Mu>1.0e-12)
            {
                Mu          = std::max(P1->Props.Mu,P2->Props.Mu);
            }
            else 
            {
                Mu          = 0.0;
            }

            if (Gn < -0.001)
            {
                if (fabs(Gn)>1.0) throw new Fatal("CInteractonSphere the restitution coefficient is greater than 1");
                Gn = 2.0*sqrt((pow(log(-Gn),2.0)*(Kn/me))/(M_PI*M_PI+pow(log(-Gn),2.0)));
                Gt = 0.0;
            }
            Gn *= me;
            Gt *= me;

            Vec3_t Fn = Kn*delta*n;
            Vec3_t Fn_total = Fn + Gn*dot(n,vrel)*n;
            if (sphereTensileCutoff && dot(Fn_total,n)<0.0)
            {
                Fn_total = OrthoSys::O;
            }

            //std::pair<int,int> p;
            //p = std::make_pair(i,j);
            bool newContact = FricSpheres.count(p)==0;
            if (FricSpheres.count(p)==0) 
            {             
#ifdef USE_OMP
                omp_set_lock  (&lck);
#endif
                FricSpheres[p] = OrthoSys::O;
#ifdef USE_OMP
                omp_unset_lock(&lck);
#endif
            }
            double dtTangential = dt;
            if (sphereFirstContactCorrection && newContact && prevDelta<0.0 && delta>prevDelta)
            {
                double activationFraction = delta/(delta-prevDelta);
                if (activationFraction < 0.0) activationFraction = 0.0;
                if (activationFraction > 1.0) activationFraction = 1.0;
                dtTangential *= activationFraction;
            }
            FricSpheres[p] += vt*dtTangential;
            FricSpheres[p] -= dot(FricSpheres[p],n)*n;
            Vec3_t FricSpheresTrial = FricSpheres[p];

            Vec3_t Ft_elastic = Kt*FricSpheres[p];
            Vec3_t Ft_dashpot = Gt*vt;
            Vec3_t Ft_total = Ft_elastic + Ft_dashpot;
            // Four Coulomb modes, matching CInteractonSphere: 0 (legacy) and 2
            // (PFC) limit on the elastic normal force, 1 (LAMMPS) and 3 (Yade)
            // on the total normal force. Modes 1 and 3 cap the total tangential
            // force; mode 2 alone removes the dashpot while sliding.
            double friction_limit = Mu*norm(Fn);
            if (sphereCoulombMode == 1 || sphereCoulombMode == 3)
            {
                friction_limit = Mu*norm(Fn_total);
            }

            // Same three choices as CInteractonSphere::CalcForce; see the
            // comment there. Only mode 1 triggers on the total force, modes 1
            // and 3 cap the total, and only mode 2 removes the dashpot.
            Vec3_t FricSpheresNew = FricSpheresTrial;

            bool const triggerOnElastic = sphereCoulombMode != 1;
            bool const capTotal = sphereCoulombMode == 1 || sphereCoulombMode == 3;
            double const triggerNorm = triggerOnElastic ? norm(Ft_elastic) : norm(Ft_total);
            if (triggerNorm > friction_limit)
            {
                if (capTotal)
                {
                    // Project onto the admissible total-force ball. An elastic
                    // trigger can fire with a total already inside it, or zero.
                    double const totalNorm = norm(Ft_total);
                    if (totalNorm > friction_limit)
                        Ft_total = friction_limit*Ft_total/totalNorm;
                    Ft_elastic = Ft_total - Ft_dashpot;
                }
                else if (norm(Ft_elastic) > 0.0)
                {
                    Ft_elastic = friction_limit*Ft_elastic/norm(Ft_elastic);
                    Ft_total = Ft_elastic + Ft_dashpot;
                }
                FricSpheresNew = Kt>0.0 ? Ft_elastic/Kt : OrthoSys::O;
                if (sphereCoulombMode == 2)
                {
                    Ft_dashpot = OrthoSys::O;
                    Ft_total = Ft_elastic;
                }
            }
            FricSpheres[p] = FricSpheresNew;

            Vec3_t F = Fn_total + Ft_total;
            //Vec3_t F = Fn + P1->Props.Gn*dot(n,vrel)*n + P1->Props.Gt*vt;
            Vec3_t F1   = -F;
            Vec3_t F2   =  F;

            Vec3_t T, Tt;
            Tt = cross (x1,F);
            Quaternion_t q;
            Conjugate (P1->Q,q);
            Rotation  (Tt,q,T);
            Vec3_t T1 = -T;

            Tt = cross (x2,F);
            Conjugate (P2->Q,q);
            Rotation  (Tt,q,T);
            Vec3_t T2 =  T;
            
            //std::cout << "3" << std::endl;


            //rolling resistance
            if (dot(F,n)<0) F-=dot(F,n)*n;
            Vec3_t Normal = Fn/norm(Fn);
            Vec3_t Vr = P1->Props.R*P2->Props.R*cross(Vec3_t(t1 - t2),Normal)/(P1->Props.R+P2->Props.R);
            if (RollSpheres.count(p)==0) 
            {
#ifdef USE_OMP
                omp_set_lock  (&lck);
#endif
                RollSpheres[p] = OrthoSys::O;
#ifdef USE_OMP
                omp_unset_lock(&lck);
#endif
            }
            RollSpheres[p] += Vr*dt;
            RollSpheres[p] -= dot(RollSpheres[p],Normal)*Normal;
            Vec3_t tan = RollSpheres[p];
            if (norm(tan)>0.0) tan/=norm(tan);
            double Kr = beta*Kt;
            if (norm(RollSpheres[p])>eta*Mu*norm(Fn)/Kr)
            {
                RollSpheres[p] = eta*Mu*norm(Fn)/Kr*tan;
            }
            Vec3_t Ft = -Kr*RollSpheres[p];

            //std::cout << "4" << std::endl;

            Tt = P1->Props.R*cross(Normal,Ft);
            Conjugate (P1->Q,q);
            Rotation  (Tt,q,T);
            T1 += T;
//
            Tt = P2->Props.R*cross(Normal,Ft);
            Conjugate (P2->Q,q);
            Rotation  (Tt,q,T);
            T2 -= T;

#ifdef USE_OMP
            omp_set_lock  (&P1->lck);
#endif
            P1->F += F1;
            P1->T += T1;
#ifdef USE_OMP
            omp_unset_lock(&P1->lck);
            omp_set_lock  (&P2->lck);
#endif
            P2->F += F2;
            P2->T += T2;
#ifdef USE_OMP
            omp_unset_lock(&P2->lck);
#endif
        }
    }
    
}

// Auxiliar methods

inline void Domain::LinearMomentum (Vec3_t & L)
{
    L = 0.,0.,0.;
    for (size_t i=0; i<Particles.Size(); i++)
    {
        L += Particles[i]->Props.m*Particles[i]->v;
    }
}

inline void Domain::AngularMomentum (Vec3_t & L)
{
    L = 0.,0.,0.;
    for (size_t i=0; i<Particles.Size(); i++)
    {
        Vec3_t t1,t2;
        t1 = Particles[i]->I(0)*Particles[i]->w(0),Particles[i]->I(1)*Particles[i]->w(1),Particles[i]->I(2)*Particles[i]->w(2);
        Rotation (t1,Particles[i]->Q,t2);
        L += Particles[i]->Props.m*cross(Particles[i]->x,Particles[i]->v)+t2;
    }
}

inline double Domain::CalcEnergy (double & Ekin, double & Epot)
{
    // kinematic energy
    Ekin = 0.0;
    for (size_t i=0; i<Particles.Size(); i++)
    {
        Particles[i]->Ekin = 0.5*Particles[i]->Props.m*dot(Particles[i]->v,Particles[i]->v);
        Particles[i]->Erot = 0.5*(Particles[i]->I(0)*Particles[i]->w(0)*Particles[i]->w(0)
                                +Particles[i]->I(1)*Particles[i]->w(1)*Particles[i]->w(1)
                                +Particles[i]->I(2)*Particles[i]->w(2)*Particles[i]->w(2));
        Ekin += Particles[i]->Ekin + Particles[i]->Erot;
    }

    // potential energy and the dissipated work.  Every contact keeps a cumulative
    // counter of the work its dashpots and its friction have removed, so the totals are
    // the sums over the current contact list (and are what the energy output prints).
    Epot  = 0.0;
    Evis  = 0.0;
    Efric = 0.0;
    for (auto it=PairtoCInt.begin();it!=PairtoCInt.end();++it)
    {
        Epot  += it->second->Epot;
        Evis  += it->second->dEvis;
        Efric += it->second->dEfric;
    }

    // total energy
    return Ekin + Epot;
}

inline double Domain::CriticalDt ()
{
    if (ContactLaw==0)
    {
        double MaxKn   =  0.0;
        double MaxBn   =  0.0;
        double MinMass = -1.0;
        for (size_t i=0; i<Particles.Size(); i++) 
        { 
            if (Particles[i]->IsFree())
            {
                if (Particles[i]->Props.Kn > MaxKn  ) MaxKn   = Particles[i]->Props.Kn;
                if (Particles[i]->Props.m  < MinMass||(MinMass<0.0)) MinMass = Particles[i]->Props.m;
            }
        }
        for (size_t i=0; i<BInteractons.Size(); i++)
        {
            double pbn = std::max(BInteractons[i]->Bn/BInteractons[i]->L0,BInteractons[i]->Bt/BInteractons[i]->L0);
            if (pbn > MaxBn) MaxBn = pbn;
        }

        return 0.1*sqrt(MinMass/(MaxKn+MaxBn));
    }
    else if (ContactLaw==1)
    {
        double MaxKn   =  0.0;
        double MinMass = -1.0;
        for (size_t i=0; i<Particles.Size(); i++) 
        { 
            if (Particles[i]->IsFree())
            {
                if (Particles[i]->Props.Kn > MaxKn  ) MaxKn   = Particles[i]->Props.Kn;
                if (Particles[i]->Props.m  < MinMass||(MinMass<0.0)) MinMass = Particles[i]->Props.m/Particles[i]->Dmax;
            }
        }

        return 0.1*sqrt(MinMass/MaxKn);
    }
    return 0.0;
}

inline void Domain::EnergyOutput (size_t IdxOut, std::ostream & OF)
{
    // header
    if (IdxOut==0)
    {
        OF << Util::_10_6 << "Time" << Util::_8s << "Ekin" << Util::_8s << "Epot" << Util::_8s << "Evis" << Util::_8s << "Efric" << Util::_8s << "Wext" << std::endl;
    }
    double Ekin,Epot;
    CalcEnergy(Ekin,Epot);
    OF << Util::_10_6 << Time << Util::_8s << Ekin << Util::_8s << Epot << Util::_8s << Evis << Util::_8s << Efric << Util::_8s << Wext << std::endl;
}

inline void Domain::GetGSD (Array<double> & X, Array<double> & Y, Array<double> & D, size_t NDiv) const
{
    // calc GSD information
    Array<double> Vg;
    double Vs = 0.0;

    for (size_t i=0; i<Particles.Size(); i++)
    {
        Particle * P = Particles[i];
        double Diam = sqrt((P->MaxX()-P->MinX())*(P->MaxX()-P->MinX())+(P->MaxY()-P->MinY())*(P->MaxY()-P->MinY())+(P->MaxZ()-P->MinZ())*(P->MaxX()-P->MinX()));
        Vs += Particles[i]->Props.V;
        Vg.Push(Particles[i]->Props.V);
        D.Push(Diam);
    }
    double Dmin  = D[D.TheMin()]; // minimum diameter
    double Dmax  = D[D.TheMax()]; // maximum diameter
    double Dspan = (Dmax-Dmin)/NDiv;
    for (size_t i=0; i<=NDiv; i++)
    {
        X.Push (i*Dspan+Dmin);
        double cumsum = 0;
        for (size_t j=0; j<D.Size(); j++)
        {
            if (D[j]<=i*Dspan+Dmin) cumsum++;
        }
        Y.Push (cumsum/Particles.Size());
    }
}

inline void Domain::Clusters ()
{
    Array<int> connections;
    for (size_t i=0;i<BInteractons.Size();i++)
    {
        if (BInteractons[i]->valid)
        {
            connections.Push(BInteractons[i]->P1->Index);
            connections.Push(BInteractons[i]->P2->Index);
        }
    }

    Util::Tree tree(connections);
    tree.GetClusters(Listofclusters);
    for (size_t i=0;i<Listofclusters.Size();i++)
    {
        for (size_t j=0;j<Listofclusters[i].Size();j++)
        {
            Particles[Listofclusters[i][j]]->Cluster = i;
        }
    }
    //std::cout << Listofclusters.Size() << std::endl;
    //std::cout << BInteractons.Size() << std::endl;
}

inline void Domain::DelParticles (Array<int> const & Tags)
{
    Array<int> idxs; // indices to be deleted
    for (size_t i=0; i<Particles.Size(); ++i)
    {
        for (size_t j=0; j<Tags.Size(); ++j)
        {
            if (Particles[i]->Tag==Tags[j]) idxs.Push(i);
        }
    }
    //if (idxs.Size()<1) throw new Fatal("Domain::DelParticles: Could not find any particle to be deleted");
    if (idxs.Size()<1) std::cout<< "Warning: Domain::DelParticles: Could not find any particle to be deleted" << std::endl;
    Particles.DelItems (idxs);
    for (size_t i=0; i<Particles.Size(); ++i)
    {
        Particles[i]->Index = i;
    }
}

inline void Domain::DelParticlesIdx (Array<int> const & idxs)
{
    //if (idxs.Size()<1) throw new Fatal("Domain::DelParticlesIdx: no particles to be deleted");
    if (idxs.Size()<1) std::cout<< "Warning: Domain::DelParticles: Could not find any particle to be deleted" << std::endl;
    Particles.DelItems (idxs);
    for (size_t i=0; i<Particles.Size(); ++i)
    {
        Particles[i]->Index = i;
    }
}

inline Particle * Domain::GetParticle (int Tag, bool Check)
{
    size_t idx   = 0;
    size_t count = 0;
    for (size_t i=0; i<Particles.Size(); ++i)
    {
        if (Particles[i]->Tag==Tag)
        {
            if (!Check) return Particles[i];
            idx = i;
            count++;
        }
    }
    if      (count==0) throw new Fatal("Domain::GetParticle: Could not find Particle with Tag==%d",Tag);
    else if (count>1)  throw new Fatal("Domain::GetParticle: There are more than one particle with Tag==%d",Tag);
    return Particles[idx];
}

inline Particle const & Domain::GetParticle (int Tag, bool Check) const
{
    size_t idx   = 0;
    size_t count = 0;
    for (size_t i=0; i<Particles.Size(); ++i)
    {
        if (Particles[i]->Tag==Tag)
        {
            if (!Check) return (*Particles[i]);
            idx = i;
            count++;
        }
    }
    if      (count==0) throw new Fatal("Domain::GetParticle: Could not find Particle with Tag==%d",Tag);
    else if (count>1)  throw new Fatal("Domain::GetParticle: There are more than one particle with Tag==%d",Tag);
    return (*Particles[idx]);
}

inline void Domain::GetParticles (int Tag, Array<Particle*> & P)
{
    P.Resize(0);
    for (size_t i=0; i<Particles.Size(); ++i)
    {
        if (Particles[i]->Tag==Tag) P.Push(Particles[i]);
    }
    if (P.Size()==0) throw new Fatal("Domain::GetParticles: Could not find any Particle with Tag==%d",Tag);
}

#ifdef USE_CUDA
//////////////////////////////////////////// CUDA IMPLEMENTATION ///////////////////////////////////////////
inline void Domain::UpLoadDevice(size_t Nc, bool first,bool updateState)
{
    if (updateState)
    {
        // Ordinary coupled Solve initializes DEM particles directly, without
        // the standalone Solve bootstrap. Legacy movement does not consume VV
        // accelerations, but the shared upload still needs valid zero buffers.
        if (!UseVelocityVerlet)
        {
            if (A.Size()!=Particles.Size())
            {
                A.Resize(Particles.Size());
                for (size_t i=0;i<A.Size();i++) A[i]=OrthoSys::O;
            }
            if (Wdot.Size()!=Particles.Size())
            {
                Wdot.Resize(Particles.Size());
                for (size_t i=0;i<Wdot.Size();i++) Wdot[i]=OrthoSys::O;
            }
        }
        if (A.Size()!=Particles.Size() || Wdot.Size()!=Particles.Size())
            throw new Fatal("VV device upload requires initialized acceleration state");
    }
    if (first)
    {
        demaux.Time = Time;
        demaux.iter = iter;
        demaux.dt   = Dt;
        demaux.Per.x  = Per(0);
        demaux.Per.y  = Per(1);
        demaux.Per.z  = Per(2);
        demaux.Xmin   = Xmin;
        demaux.Ymin   = Ymin;
        demaux.Zmin   = Zmin;
        demaux.Xmax   = Xmax;
        demaux.Ymax   = Ymax;
        demaux.Zmax   = Zmax;
        demaux.px     = (Xmax-Xmin)>Alpha;
        demaux.py     = (Ymax-Ymin)>Alpha;
        demaux.pz     = (Zmax-Zmin)>Alpha;
        demaux.nparts = Particles.Size();

        demaux.nverts = 0;
        demaux.nedges = 0;
        demaux.nfaces = 0;
        demaux.nfacid = 0;

        for (size_t ip=0;ip<Particles.Size();ip++)
        {
            demaux.nverts +=   Particles[ip]->Verts.Size();
            demaux.nedges += 2*Particles[ip]->Edges.Size();
            demaux.nfaces += 2*Particles[ip]->Faces.Size();
            for (size_t idf=0;idf<Particles[ip]->Faces.Size();idf++)
            {
                demaux.nfacid += Particles[ip]->Faces[idf]->Edges.Size();
            }
        }

        thrust::host_vector<ParticleCU>    hParticlesCU   (Particles.Size());
        thrust::host_vector<DynParticleCU> hDynParticlesCU(Particles.Size());
        thrust::host_vector<real3>         hVertsCU       (demaux.nverts   );
        thrust::host_vector<size_t>        hEdgesCU       (demaux.nedges   );
        thrust::host_vector<size_t>        hFacidCU       (demaux.nfacid   );
        thrust::host_vector<size_t>        hFacesCU       (demaux.nfaces   );

        size_t idv = 0;
        size_t ide = 0;
        size_t idf = 0;
        size_t idg = 0;
        for (size_t ip=0;ip<Particles.Size();ip++)
        {
            hParticlesCU[ip] .Nvi = idv;
            Particles   [ip]->Nvi = idv;
            for (size_t iv=0;iv<Particles[ip]->Verts.Size();iv++)
            {
                hVertsCU[idv].x = (*Particles[ip]->Verts[iv])(0);
                hVertsCU[idv].y = (*Particles[ip]->Verts[iv])(1);
                hVertsCU[idv].z = (*Particles[ip]->Verts[iv])(2);
                idv++;
            }
            hParticlesCU[ip].Nvf = idv;

            hParticlesCU[ip] .Nei = ide;
            Particles   [ip]->Nei = ide;
            for (size_t ie=0;ie<Particles[ip]->EdgeCon.Size();ie++)
            {
                hEdgesCU[2*ide  ] = Particles[ip]->EdgeCon[ie][0]+hParticlesCU[ip].Nvi;
                hEdgesCU[2*ide+1] = Particles[ip]->EdgeCon[ie][1]+hParticlesCU[ip].Nvi;
                ide++;
            }
            hParticlesCU[ip].Nef = ide;

            hParticlesCU[ip] .Nfi = idf;
            Particles   [ip]->Nfi = idf;
            for (size_t ic=0;ic<Particles[ip]->FaceCon.Size();ic++)
            {
                hFacesCU[2*idf  ] = idg;
                for (size_t ig=0;ig<Particles[ip]->FaceCon[ic].Size();ig++)
                {
                    hFacidCU[idg] = Particles[ip]->FaceCon[ic][ig]+hParticlesCU[ip].Nvi;
                    idg++;
                }
                hFacesCU[2*idf+1] = idg;
                idf++;                
            }
            hParticlesCU[ip].Nff = idf;
        }

        //std::cout << "2" << std::endl;
        #pragma omp parallel for schedule(static) num_threads(Nc)
        for (size_t ip=0;ip<Particles.Size();ip++)
        {
            // Normally UpdateContacts()/InitializeVelocity() already prepared
            // the caches.  This catches direct UploadDevice() calls or host
            // edits after initialization; unchanged particles only compare.
            Particles[ip]->UpdateRotCacheIfChanged();
            UploadParticle(hDynParticlesCU[ip],hParticlesCU[ip],*Particles[ip]);
        }
        
        
        //std::cout << "3" << std::endl;
        bMaxDCU        .resize(demaux.nverts);
        bParticlesCU   .resize(hParticlesCU   .size());
        bDynParticlesCU.resize(hDynParticlesCU.size());
        bVertsCU       .resize(hVertsCU       .size());
        bVertsoCU      .resize(hVertsCU       .size());
        bEdgesCU       .resize(hEdgesCU       .size());
        bFacidCU       .resize(hFacidCU       .size());
        bFacesCU       .resize(hFacesCU       .size());
        thrust::copy(hParticlesCU   .begin(), hParticlesCU   .end(), bParticlesCU   .begin());
        thrust::copy(hDynParticlesCU.begin(), hDynParticlesCU.end(), bDynParticlesCU.begin());
        thrust::copy(hVertsCU       .begin(), hVertsCU       .end(), bVertsCU       .begin());
        thrust::copy(hVertsCU       .begin(), hVertsCU       .end(), bVertsoCU      .begin());
        thrust::copy(hEdgesCU       .begin(), hEdgesCU       .end(), bEdgesCU       .begin());
        thrust::copy(hFacidCU       .begin(), hFacidCU       .end(), bFacidCU       .begin());
        thrust::copy(hFacesCU       .begin(), hFacesCU       .end(), bFacesCU       .begin());
        pMaxDCU          = thrust::raw_pointer_cast(bMaxDCU        .data());
        pParticlesCU     = thrust::raw_pointer_cast(bParticlesCU   .data());
        pDynParticlesCU  = thrust::raw_pointer_cast(bDynParticlesCU.data());
        pVertsCU         = thrust::raw_pointer_cast(bVertsCU       .data());
        pVertsoCU        = thrust::raw_pointer_cast(bVertsoCU      .data());
        pEdgesCU         = thrust::raw_pointer_cast(bEdgesCU       .data());
        pFacidCU         = thrust::raw_pointer_cast(bFacidCU       .data());
        pFacesCU         = thrust::raw_pointer_cast(bFacesCU       .data());

    }
   

 if (updateState){
    thrust::host_vector<real3> hA(demaux.nparts);
    for (size_t i = 0; i < demaux.nparts; i++)
        hA[i] = make_real3(A[i](0), A[i](1), A[i](2));

    bA.resize(hA.size());
    thrust::copy(hA.begin(), hA.end(), bA.begin());
    pA = thrust::raw_pointer_cast(bA.data());
    //gpuErrchk(cudaGetLastError());

    thrust::host_vector<real3> hWdot(demaux.nparts);
    for (size_t i = 0; i < demaux.nparts; i++)
        hWdot[i] = make_real3(Wdot[i](0), Wdot[i](1), Wdot[i](2));

    bWdot.resize(hWdot.size());
    thrust::copy(hWdot.begin(), hWdot.end(), bWdot.begin());
    pWdot = thrust::raw_pointer_cast(bWdot.data());
    //gpuErrchk(cudaGetLastError());
}




// upload the domain boundaries
        demaux.Per.x  = Per(0);
        demaux.Per.y  = Per(1);
        demaux.Per.z  = Per(2);
        demaux.Xmin   = Xmin;
        demaux.Ymin   = Ymin;
        demaux.Zmin   = Zmin;
        demaux.Xmax   = Xmax;
        demaux.Ymax   = Ymax;
        demaux.Zmax   = Zmax;
        demaux.px     = (Xmax-Xmin)>1e-12;
        demaux.py     = (Ymax-Ymin)>1e-12;
        demaux.pz     = (Zmax-Zmin)>1e-12;
        // The CUDA kernels implement only modes 0 (legacy) and 1 (LAMMPS).
        // Modes 2 (PFC) and 3 (Yade) are CPU only; clamp them here and say so,
        // rather than silently running a different law than the one selected.
        demaux.sphereCoulombMode = SphereCoulombMode;
        if (demaux.sphereCoulombMode > 3) demaux.sphereCoulombMode = 0;
        if (demaux.sphereCoulombMode > 1)
        {
            if (!SphereCoulombModeCpuOnlyWarned)
            {
                std::cout << "Warning: SphereCoulombMode " << SphereCoulombMode
                          << " is CPU only; the CUDA kernels implement modes 0 and 1. "
                          << "This run uses mode 0 on the device." << std::endl;
                SphereCoulombModeCpuOnlyWarned = true;
            }
            demaux.sphereCoulombMode = 0;
        }
        demaux.sphereTensileCutoff = SphereTensileCutoff;
        demaux.sphereFirstContactCorrection = SphereFirstContactCorrection;

    demaux.nvvint = 0;
    demaux.neeint = 0;
    demaux.nvfint = 0;
    demaux.nfvint = 0;
    demaux.ncoint = Interactons.Size();

    size_t idvv = 0;
    size_t idee = 0;
    size_t idvf = 0;
    size_t idfv = 0;

    size_t * Ivv = new size_t[2*demaux.ncoint];
    size_t * Iee = new size_t[2*demaux.ncoint];
    size_t * Ivf = new size_t[2*demaux.ncoint];
    size_t * Ifv = new size_t[2*demaux.ncoint];

    for (size_t ii=0;ii<Interactons.Size();ii++)
    {
        size_t i1 = Interactons[ii]->I1;
        size_t i2 = Interactons[ii]->I2;
        size_t hash = HashFunction(i1,i2);
        DEM::CInteracton * Ci = PairtoCInt[hash];
        Ivv[2*ii  ] = idvv;
        Iee[2*ii  ] = idee;
        Ivf[2*ii  ] = idvf;
        Ifv[2*ii  ] = idfv;
        if (Particles[i1]->Verts.Size()==1 && Particles[i2]->Verts.Size()==1)
        {
            demaux.nvvint++;
            idvv++;
        }
        else
        {
            demaux.neeint += Ci->Lee.Size();
            demaux.nvfint += Ci->Lvf.Size();
            demaux.nfvint += Ci->Lfv.Size();
            idee += Ci->Lee.Size();
            idvf += Ci->Lvf.Size();
            idfv += Ci->Lfv.Size();
        }
        Ivv[2*ii+1] = idvv;
        Iee[2*ii+1] = idee;
        Ivf[2*ii+1] = idvf;
        Ifv[2*ii+1] = idfv;
    }

    thrust::host_vector<InteractonCU>    hInteractons     (demaux.ncoint);
    thrust::host_vector<ComInteractonCU> hComInteractons  (demaux.ncoint);
    thrust::host_vector<DynInteractonCU> hDynInteractonsVV(demaux.nvvint);
    thrust::host_vector<DynInteractonCU> hDynInteractonsEE(demaux.neeint);
    thrust::host_vector<DynInteractonCU> hDynInteractonsVF(demaux.nvfint);
    thrust::host_vector<DynInteractonCU> hDynInteractonsFV(demaux.nfvint);

    //size_t idvv = 0;
    //size_t idee = 0;
    //size_t idvf = 0;
    //size_t idfv = 0;

    #pragma omp parallel for schedule(static) num_threads(Nc)
    for (size_t ii=0;ii<Interactons.Size();ii++)
    {
        size_t i1 = Interactons[ii]->I1;
        size_t i2 = Interactons[ii]->I2;
        size_t hash = HashFunction(i1,i2);
        real   r1   = Particles[i1]->Props.R;
        real   r2   = Particles[i2]->Props.R;
        DEM::CInteracton * Ci = PairtoCInt[hash];
        InteractonCU     Icu;
        // A VV pre-force rebuild uploads these AFTER pReset. Initialize the new
        // accumulators too; that reset only cleared the previous contact array.
        ComInteractonCU CIcu = {};
        Icu.BothFree= Ci->BothFree;
        Icu.Kn      = Ci->Kn;
        Icu.Kt      = Ci->Kt;
        Icu.Gn      = Ci->Gn;
        Icu.Gt      = Ci->Gt;
        Icu.Mu      = Ci->Mu;
        Icu.Fnf     = make_real3(0.0,0.0,0.0);
        Icu.Ftf     = make_real3(0.0,0.0,0.0);
        CIcu.I1     = i1;
        CIcu.I2     = i2;
        CIcu.Epot   = 0.0;
        CIcu.dEvis  = 0.0;
        CIcu.dEfric = 0.0;
        CIcu.Nc = 0;
        CIcu.NormalOverlap = 0.0;
        if (first)
        {
            // Preserve the CPU entry-state energy balance for output at time zero.
            // Reset clears these before the first GPU force evaluation; rebuilds
            // still start with empty accumulators and never replay old forces.
            auto pack=[](Vec3_t const &v) { return make_real3(v(0),v(1),v(2)); };
            CIcu.Fnnet=pack(Ci->Fnet);CIcu.Ftnet=pack(Ci->Ftnet);
            CIcu.Fndpot=pack(Ci->Fndpot);CIcu.Ftdpot=pack(Ci->Ftdpot);
            CIcu.Fther=pack(Ci->Fther);CIcu.Epot=Ci->Epot;
            CIcu.dEvis=Ci->dEvis;CIcu.dEfric=Ci->dEfric;
            CIcu.Nc=Ci->Nc;CIcu.NormalOverlap=Ci->NormalOverlap;
        }
        if (Particles[i1]->Verts.Size()==1 && Particles[i2]->Verts.Size()==1)
        {

                DEM::CInteractonSphere * Cis = static_cast<DEM::CInteractonSphere *>(Ci);
                
                Icu.Beta    = Cis->beta;
                Icu.Eta     = Cis->eta;

                DynInteractonCU DIcu;
                DIcu.Dmax1  = r1;
                DIcu.Dmax2  = r2;
                DIcu.Idx    = ii;
                double tangentialStiffness = Cis->Kt;
                if (ContactLaw==1) tangentialStiffness *= sqrt(std::max(0.0,Cis->PrevDelta));
                Vec3_t Ft = Cis->Fdvv*tangentialStiffness;
                DIcu.Ft = make_real3(Ft(0),Ft(1),Ft(2));
                // Fdr stores rolling FORCE in both CPU sphere laws, just like
                // DynInteractonCU::Fr. Only Fdvv above is a displacement history.
                Ft = Cis->Fdr;
                DIcu.Fr = make_real3(Ft(0),Ft(1),Ft(2));
                DIcu.PrevDelta = Cis->PrevDelta;
                DIcu.InContact = Cis->InContact;

                hDynInteractonsVV[Ivv[2*ii]] = DIcu;
                //hDynInteractonsVV[idvv] = DIcu;
                //idvv++;
        }
        else
        {
            for (size_t iee=0;iee<Ci->Lee.Size();iee++)
            {
                size_t if1  = Ci->Lee[iee].first ;
                size_t if2  = Ci->Lee[iee].second;
                DynInteractonCU DIcu;
                DIcu.Dmax1   = Particles[i1]->Edges[if1]->Dmax + r1;
                DIcu.Dmax2   = Particles[i2]->Edges[if2]->Dmax + r2;
                DIcu.Idx     = ii;
                DIcu.IF1     = if1 + Particles[i1]->Nei;
                DIcu.IF2     = if2 + Particles[i2]->Nei;
                DIcu.PrevDelta = 0.0;
                DIcu.InContact = false;

                size_t p    = HashFunction(if1,if2);
                Vec3_t Ft   = OrthoSys::O;
                if (Ci->Fdee.count(p)!=0) Ft = Ci->Fdee[p]*Ci->Kt;
                DIcu.Ft     = make_real3(Ft(0),Ft(1),Ft(2));

                hDynInteractonsEE[Iee[2*ii]+iee] = DIcu;
                //hDynInteractonsEE[idee] = DIcu;
                //idee ++;
            }
            for (size_t ivf=0;ivf<Ci->Lvf.Size();ivf++)
            {
                size_t if1  = Ci->Lvf[ivf].first ;
                size_t if2  = Ci->Lvf[ivf].second;
                DynInteractonCU DIcu;
                DIcu.Dmax1   = r1;
                DIcu.Dmax2   = Particles[i2]->Faces[if2]->Dmax + r2;
                DIcu.Idx     = ii;
                DIcu.IF1     = if1 + Particles[i1]->Nvi;
                DIcu.IF2     = if2 + Particles[i2]->Nfi;
                DIcu.PrevDelta = 0.0;
                DIcu.InContact = false;

                size_t p    = HashFunction(if1,if2);
                Vec3_t Ft   = OrthoSys::O;
                if (Ci->Fdvf.count(p)!=0) Ft = Ci->Fdvf[p]*Ci->Kt;
                DIcu.Ft     = make_real3(Ft(0),Ft(1),Ft(2));

                hDynInteractonsVF[Ivf[2*ii]+ivf] = DIcu;
                //hDynInteractonsVF[idvf] = DIcu;
                //idvf ++;
            }
            for (size_t ifv=0;ifv<Ci->Lfv.Size();ifv++)
            {
                size_t if1  = Ci->Lfv[ifv].first ;
                size_t if2  = Ci->Lfv[ifv].second;
                DynInteractonCU DIcu;
                DIcu.Dmax1   = Particles[i1]->Faces[if1]->Dmax + r1;
                DIcu.Dmax2   = r2;
                DIcu.Idx     = ii;
                DIcu.IF1     = if1 + Particles[i1]->Nfi;
                DIcu.IF2     = if2 + Particles[i2]->Nvi;
                DIcu.PrevDelta = 0.0;
                DIcu.InContact = false;

                size_t p    = HashFunction(if1,if2);
                Vec3_t Ft   = OrthoSys::O;
                if (Ci->Fdfv.count(p)!=0) Ft = Ci->Fdfv[p]*Ci->Kt;
                DIcu.Ft     = make_real3(Ft(0),Ft(1),Ft(2));

                hDynInteractonsFV[Ifv[2*ii]+ifv] = DIcu;
                //hDynInteractonsFV[idfv] = DIcu;
                //idfv ++;
            }
        }
        hInteractons     [ii  ] = Icu;
        hComInteractons  [ii  ] = CIcu;
    } 

    delete [] Ivv;
    delete [] Iee;
    delete [] Ivf;
    delete [] Ifv;
    
    bInteractons     .resize(hInteractons     .size());
    bComInteractons  .resize(hComInteractons  .size());
    bDynInteractonsVV.resize(hDynInteractonsVV.size());
    bDynInteractonsEE.resize(hDynInteractonsEE.size());
    bDynInteractonsVF.resize(hDynInteractonsVF.size());
    bDynInteractonsFV.resize(hDynInteractonsFV.size());

    thrust::copy(hInteractons     .begin(),hInteractons     .end(),bInteractons     .begin());
    thrust::copy(hComInteractons  .begin(),hComInteractons  .end(),bComInteractons  .begin());
    thrust::copy(hDynInteractonsVV.begin(),hDynInteractonsVV.end(),bDynInteractonsVV.begin());
    thrust::copy(hDynInteractonsEE.begin(),hDynInteractonsEE.end(),bDynInteractonsEE.begin());
    thrust::copy(hDynInteractonsVF.begin(),hDynInteractonsVF.end(),bDynInteractonsVF.begin());
    thrust::copy(hDynInteractonsFV.begin(),hDynInteractonsFV.end(),bDynInteractonsFV.begin());
   
    pInteractons      = thrust::raw_pointer_cast(bInteractons     .data());
    pComInteractons   = thrust::raw_pointer_cast(bComInteractons  .data());
    pDynInteractonsVV = thrust::raw_pointer_cast(bDynInteractonsVV.data());
    pDynInteractonsEE = thrust::raw_pointer_cast(bDynInteractonsEE.data());
    pDynInteractonsVF = thrust::raw_pointer_cast(bDynInteractonsVF.data());
    pDynInteractonsFV = thrust::raw_pointer_cast(bDynInteractonsFV.data());

    //if (!first) cudaFree  (pdemaux);
    if (pdemaux!=NULL) cudaFree  (pdemaux);
    cudaMalloc(&pdemaux, sizeof(dem_aux));
    //gpuErrchk( cudaGetLastError() );
    cudaMemcpy(pdemaux, &demaux, sizeof(dem_aux), cudaMemcpyHostToDevice);
    //gpuErrchk( cudaGetLastError() );
    //std::cout << "4" << std::endl;
    //
}

inline void Domain::SetVelocityDevice (size_t idx, double vx, double vy, double vz)
{
    if (idx>=Particles.Size() || !(Dt>0.0))
        throw new Fatal("SetVelocityDevice requires an uploaded particle and positive timestep");
    auto const *p=Particles[idx];
    SetPrescribedVelocity<<<1,1>>>(pDynParticlesCU,idx,make_real3(vx,vy,vz),
                                  p->vxf,p->vyf,p->vzf,Dt);
}

inline void Domain::DnLoadDevice(size_t Nc, bool force)
{
    thrust::host_vector<DynParticleCU> hDynParticlesCU = bDynParticlesCU;
    thrust::host_vector<real3>         hVertsCU        = bVertsCU;
   
    #pragma omp parallel for schedule(static) num_threads(Nc)
    for (size_t ip=0;ip<Particles.Size();ip++)
    {
        DnloadParticle(hDynParticlesCU[ip],*Particles[ip]);
        for (size_t iv=0;iv<Particles[ip]->Verts.Size();iv++)
        {
            size_t idv = Particles[ip]->Nvi + iv;
            (*Particles[ip]->Verts[iv])(0) = hVertsCU[idv].x;
            (*Particles[ip]->Verts[iv])(1) = hVertsCU[idv].y;
            (*Particles[ip]->Verts[iv])(2) = hVertsCU[idv].z;
        }
        for (size_t ie=0;ie<Particles[ip]->Edges.Size();ie++)
        {
            Particles[ip]->Edges[ie]->UpdatedL();
        }
        for (size_t ic=0;ic<Particles[ip]->Faces.Size();ic++)
        {
            Particles[ip]->Faces[ic]->UpdatedL();
        }
    }

    if (force)
    {
        thrust::host_vector<ComInteractonCU> hComInteractons   = bComInteractons;
        thrust::host_vector<DynInteractonCU> hDynInteractonsVV = bDynInteractonsVV;
        thrust::host_vector<DynInteractonCU> hDynInteractonsEE = bDynInteractonsEE;
        thrust::host_vector<DynInteractonCU> hDynInteractonsVF = bDynInteractonsVF;
        thrust::host_vector<DynInteractonCU> hDynInteractonsFV = bDynInteractonsFV;

        #pragma omp parallel for schedule(static) num_threads(Nc)
        for (size_t ivv=0;ivv<hDynInteractonsVV.size();ivv++)
        {
            size_t id = hDynInteractonsVV[ivv].Idx;
            size_t i1 = hComInteractons  [id ].I1;
            size_t i2 = hComInteractons  [id ].I2;
            size_t hash = HashFunction(i1,i2);
            DEM::CInteracton * Ci = PairtoCInt[hash];
            DEM::CInteractonSphere * Cis = static_cast<DEM::CInteractonSphere *>(Ci);
            double tangentialStiffness = Cis->Kt;
            if (ContactLaw==1)
                tangentialStiffness *= sqrt(std::max(0.0,static_cast<double>(hDynInteractonsVV[ivv].PrevDelta)));
            if (tangentialStiffness>0.0)
            {
                Cis->Fdvv(0) = hDynInteractonsVV[ivv].Ft.x/tangentialStiffness;
                Cis->Fdvv(1) = hDynInteractonsVV[ivv].Ft.y/tangentialStiffness;
                Cis->Fdvv(2) = hDynInteractonsVV[ivv].Ft.z/tangentialStiffness;
            }
            else Cis->Fdvv = OrthoSys::O;
            Cis->Fdr = Vec3_t(hDynInteractonsVV[ivv].Fr.x,
                              hDynInteractonsVV[ivv].Fr.y,
                              hDynInteractonsVV[ivv].Fr.z);
            Cis->PrevDelta = hDynInteractonsVV[ivv].PrevDelta;
            Cis->InContact = hDynInteractonsVV[ivv].InContact;
        }

        #pragma omp parallel for schedule(static) num_threads(Nc)
        for (size_t iee=0;iee<hDynInteractonsEE.size();iee++)
        {
            size_t id = hDynInteractonsEE[iee].Idx;
            size_t i1 = hComInteractons  [id ].I1;
            size_t i2 = hComInteractons  [id ].I2;
            size_t f1 = hDynInteractonsEE[iee].IF1-Particles[i1]->Nei;
            size_t f2 = hDynInteractonsEE[iee].IF2-Particles[i2]->Nei;
            size_t hash = HashFunction(i1,i2);
            DEM::CInteracton * Ci = PairtoCInt[hash];
            hash = HashFunction(f1,f2);
            Ci->Fdee[hash](0) = hDynInteractonsEE[iee].Ft.x/Ci->Kt;
            Ci->Fdee[hash](1) = hDynInteractonsEE[iee].Ft.y/Ci->Kt;
            Ci->Fdee[hash](2) = hDynInteractonsEE[iee].Ft.z/Ci->Kt;
        }

        #pragma omp parallel for schedule(static) num_threads(Nc)
        for (size_t ivf=0;ivf<hDynInteractonsVF.size();ivf++)
        {
            size_t id = hDynInteractonsVF[ivf].Idx;
            size_t i1 = hComInteractons  [id ].I1;
            size_t i2 = hComInteractons  [id ].I2;
            size_t f1 = hDynInteractonsVF[ivf].IF1-Particles[i1]->Nvi;
            size_t f2 = hDynInteractonsVF[ivf].IF2-Particles[i2]->Nfi;
            size_t hash = HashFunction(i1,i2);
            DEM::CInteracton * Ci = PairtoCInt[hash];
            hash = HashFunction(f1,f2);
            Ci->Fdvf[hash](0) = hDynInteractonsVF[ivf].Ft.x/Ci->Kt;
            Ci->Fdvf[hash](1) = hDynInteractonsVF[ivf].Ft.y/Ci->Kt;
            Ci->Fdvf[hash](2) = hDynInteractonsVF[ivf].Ft.z/Ci->Kt;
        }

        #pragma omp parallel for schedule(static) num_threads(Nc)
        for (size_t ifv=0;ifv<hDynInteractonsFV.size();ifv++)
        {
            size_t id = hDynInteractonsFV[ifv].Idx;
            size_t i1 = hComInteractons  [id ].I1;
            size_t i2 = hComInteractons  [id ].I2;
            size_t f1 = hDynInteractonsFV[ifv].IF1-Particles[i1]->Nfi;
            size_t f2 = hDynInteractonsFV[ifv].IF2-Particles[i2]->Nvi;
            size_t hash = HashFunction(i1,i2);
            DEM::CInteracton * Ci = PairtoCInt[hash];
            hash = HashFunction(f1,f2);
            Ci->Fdfv[hash](0) = hDynInteractonsFV[ifv].Ft.x/Ci->Kt;
            Ci->Fdfv[hash](1) = hDynInteractonsFV[ifv].Ft.y/Ci->Kt;
            Ci->Fdfv[hash](2) = hDynInteractonsFV[ifv].Ft.z/Ci->Kt;
        }

        #pragma omp parallel for schedule(static) num_threads(Nc)
        for (size_t ii=0;ii<hComInteractons.size();ii++)
        {
            DEM::CInteracton * Ci = static_cast<DEM::CInteracton *>(Interactons[ii]);
            Ci->Fnet(0)  = hComInteractons[ii].Fnnet.x;
            Ci->Fnet(1)  = hComInteractons[ii].Fnnet.y;
            Ci->Fnet(2)  = hComInteractons[ii].Fnnet.z;
            Ci->Ftnet(0) = hComInteractons[ii].Ftnet.x;
            Ci->Ftnet(1) = hComInteractons[ii].Ftnet.y;
            Ci->Ftnet(2) = hComInteractons[ii].Ftnet.z;
            Ci->Fndpot(0) = hComInteractons[ii].Fndpot.x;
            Ci->Fndpot(1) = hComInteractons[ii].Fndpot.y;
            Ci->Fndpot(2) = hComInteractons[ii].Fndpot.z;
            Ci->Ftdpot(0) = hComInteractons[ii].Ftdpot.x;
            Ci->Ftdpot(1) = hComInteractons[ii].Ftdpot.y;
            Ci->Ftdpot(2) = hComInteractons[ii].Ftdpot.z;
            Ci->Fther(0) = hComInteractons[ii].Fther.x;
            Ci->Fther(1) = hComInteractons[ii].Fther.y;
            Ci->Fther(2) = hComInteractons[ii].Fther.z;
            Ci->Epot   = hComInteractons[ii].Epot;
            Ci->dEvis  = hComInteractons[ii].dEvis;
            Ci->dEfric = hComInteractons[ii].dEfric;
            Ci->Nc = hComInteractons[ii].Nc;
            Ci->NormalOverlap = hComInteractons[ii].NormalOverlap;
            if (Ci->BothFree) // I had to do this due to the two definitions for BranchVec function
            {
                BranchVec(Ci->P2->x,Ci->P1->x,Ci->Branch,Per);
            }
            else
            {
                Ci->Branch = Ci->P1->x-Ci->P2->x;
            }
            //if (norm(Ci->Branch)<0.5*(Ci->P1->Props.R+Ci->P2->Props.R))
            //{
                //std::cout << Ci->P1->Index << " " << Ci->P2->Index << " " << Ci->P1->x << " " << Ci->P2->x << " " <<std::endl;
            //}
        }
    }
}

// Contact-list rebuild for the pre-force stage of the velocity-Verlet path.
// Unlike UpdateContactsDevice, this operation:
//  - does NOT re-upload particle dynamic state (positions, half-step velocities,
//    orientations) - the device keeps the post-drift integration state;
//  - does NOT upload A/Wdot from the host (those are stale in GPU mode; the device
//    A already holds the acceleration written by the last FinalizeVelocity);
//  - does NOT call RecomputeAccelerations (at the pre-force stage the force
//    accumulators have just been reset; recomputing would zero the accelerations
//    and corrupt the next half-step update).
// It downloads the current geometry and contact histories, rebuilds the host
// candidate/interaction records from the post-drift geometry, uploads the
// interaction structures with the preserved histories, and resets the device
// displacement reference (Vertso := Verts) so the new list is valid from the
// current geometry onward. Contact histories are preserved because surviving
// CInteractonSphere objects keep their Fdvv/Fdr/PrevDelta state across the
// download (DnLoadDevice force=true) - upload (UpLoadDevice) round trip.
inline void Domain::UpdateContactsDevicePreForce()
{
    ResetMaxD<<<demaux.nparts/Nthread+1,Nthread>>>(pVertsCU, pVertsoCU, pMaxDCU, pParticlesCU, pDynParticlesCU, pdemaux);
    DnLoadDevice(Nproc,true);

    // update host-side domain box from the device
    dem_aux dev_aux;
    if (cudaMemcpy(&dev_aux, pdemaux, sizeof(dem_aux), cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw new Fatal("Pre-force rebuild: failed to capture device auxiliary state");
    Xmin = dev_aux.Xmin;
    Xmax = dev_aux.Xmax;
    Ymin = dev_aux.Ymin;
    Ymax = dev_aux.Ymax;
    Zmin = dev_aux.Zmin;
    Zmax = dev_aux.Zmax;
    Per = Vec3_t(Xmax - Xmin, Ymax - Ymin, Zmax - Zmin);

    UpdateContacts();

    // upload interaction structures and launch extents only; updateState=false keeps
    // the device A/Wdot untouched and first=false keeps particles/verts untouched
    UpLoadDevice(Nproc,false,false);

    // Upload recreates pdemaux from the host copy. Standalone VV's MaxD has
    // already advanced the device clock, whereas the coupled Scheme A harness
    // commits its clock later. Preserve the actual input clock in either case;
    // do not change host scheduling or advance physical time during a rebuild.
    dem_aux rebuilt_aux = demaux;
    rebuilt_aux.Time = dev_aux.Time;
    rebuilt_aux.iter = dev_aux.iter;
    if (cudaMemcpy(pdemaux, &rebuilt_aux, sizeof(dem_aux), cudaMemcpyHostToDevice)!=cudaSuccess)
        throw new Fatal("Pre-force rebuild: failed to restore device clock");

    // ResetMaxD above is a wrapping operation: non-wrapped particles deliberately
    // keep their old references. A completed rebuild needs a new reference for
    // EVERY vertex, otherwise VV rebuilds on every subsequent step. These copies
    // touch only list-validity bookkeeping; particle state and A/Wdot stay intact.
    if (demaux.nverts>0)
    {
        if (cudaMemcpyAsync(pVertsoCU,pVertsCU,demaux.nverts*sizeof(real3),cudaMemcpyDeviceToDevice)!=cudaSuccess ||
            cudaMemsetAsync(pMaxDCU,0,demaux.nverts*sizeof(real))!=cudaSuccess)
            throw new Fatal("Pre-force rebuild: failed to reset displacement reference");
    }
}

inline void Domain::UpdateContactsDevice()
{


    ResetMaxD<<<demaux.nparts/Nthread+1,Nthread>>>(pVertsCU, pVertsoCU, pMaxDCU, pParticlesCU, pDynParticlesCU, pdemaux);
    DnLoadDevice(Nproc,true);

    // added to update box dimensions
    dem_aux dev_aux;
    cudaMemcpy(&dev_aux, pdemaux, sizeof(dem_aux), cudaMemcpyDeviceToHost);
    // Update host-side domain box
    Xmin = dev_aux.Xmin;
    Xmax = dev_aux.Xmax;
    Ymin = dev_aux.Ymin;
    Ymax = dev_aux.Ymax;
    Zmin = dev_aux.Zmin;
    Zmax = dev_aux.Zmax;
    Per = Vec3_t(Xmax - Xmin, Ymax - Ymin, Zmax - Zmin);

    ResetMaxD<<<demaux.nparts/Nthread+1,Nthread>>>(pVertsCU, pVertsoCU, pMaxDCU, pParticlesCU, pDynParticlesCU, pdemaux);



    UpdateContacts();


    // Re-upload particle dynamic state from host to device after host-side
    // ResetDisplacements wrapping, so device positions/velocities match the host.
    // Also re-upload A and Wdot (via updateState=true) from their current host values.
    {
        // Download static particle data from device (unchanged since initialization)
        thrust::host_vector<ParticleCU> hParticlesCU = bParticlesCU;
        thrust::host_vector<DynParticleCU> hDynParticlesCU_new(Particles.Size());
        thrust::host_vector<real3>         hVertsCU_new(demaux.nverts);
        #pragma omp parallel for schedule(static) num_threads(Nproc)
        for (size_t ip = 0; ip < Particles.Size(); ip++)
        {
            UploadParticle(hDynParticlesCU_new[ip], hParticlesCU[ip], *Particles[ip]);
            for (size_t iv = 0; iv < Particles[ip]->Verts.Size(); iv++)
            {
                size_t idv = Particles[ip]->Nvi + iv;
                hVertsCU_new[idv].x = (*Particles[ip]->Verts[iv])(0);
                hVertsCU_new[idv].y = (*Particles[ip]->Verts[iv])(1);
                hVertsCU_new[idv].z = (*Particles[ip]->Verts[iv])(2);
            }
        }

        thrust::copy(hDynParticlesCU_new.begin(), hDynParticlesCU_new.end(), bDynParticlesCU.begin());
        thrust::copy(hVertsCU_new       .begin(), hVertsCU_new       .end(), bVertsCU       .begin());
        thrust::copy(hVertsCU_new       .begin(), hVertsCU_new       .end(), bVertsoCU      .begin());
    }
    UpLoadDevice(Nproc,false,true);
    // Zero out accelerations on device so VerletStep1 does not produce a large
    // erroneous half-step from stale acceleration values
    //ZeroAccel<<<(demaux.nparts+Nthread-1)/Nthread, Nthread>>>(pA, pWdot, pDynParticlesCU, pdemaux);
    RecomputeAccelerations<<<(demaux.nparts+Nthread-1)/Nthread, Nthread>>>
    (pParticlesCU, pDynParticlesCU, pA, pWdot, pdemaux);


}
#endif

// Restart state carried by Save() and Load().  Save()/Load() already round-trip the
// particle state (x, xb, v, w, wb, Q), the thirteen per-particle properties, the
// polyhedral geometry, the contact friction maps and Time/Iter.  What they were
// missing is the state that makes a resumed run CONTINUE rather than merely start:
// the timestep and the integrator/contact options, the particle lifetime ids, and the
// sphere contact state that comes with the opt-in controls (InContact and PrevDelta,
// the latter also feeding the Hertz tangential upload).  These datasets live in the
// same HDF5 file, so there is one format and one loader.
//
// The velocity-Verlet half step is deliberately NOT stored: VerletStep recomputes it
// from v and the first force evaluation of the resumed step, and that reconstruction
// is exact (a tdem/test_saveload continuation reproduces the uninterrupted run bit for
// bit: max|dx|=|dv|=|dxb|=|dw|=|dwb|=|dQ|=0).
//
// Small HDF5 helpers, kept here rather than in the class because they are stateless:
// they take the file handle and never touch Domain.
inline void need(bool ok, char const * what)
{
    if (!ok) throw std::runtime_error(std::string("DEM restart: ")+what);
}

inline bool finite(double x)
{
    return std::isfinite(x);
}

// One-element datasets.  H5LTfind_dataset takes the BARE name while the
// H5LTread_dataset_* family takes the absolute path, so the getters strip the
// leading slash rather than leaving that trap for the caller.
inline void put_double(hid_t f, char const * name, double x)
{
    need(finite(x),name);
    hsize_t d[1] = {1};
    H5LTmake_dataset_double(f,name,1,d,&x);
}
inline void put_int(hid_t f, char const * name, int x)
{
    hsize_t d[1] = {1};
    H5LTmake_dataset_int(f,name,1,d,&x);
}
inline void put_long(hid_t f, char const * name, long x)
{
    hsize_t d[1] = {1};
    H5LTmake_dataset_long(f,name,1,d,&x);
}
inline bool get_double(hid_t f, char const * path, double & x)
{
    if (H5LTfind_dataset(f,path+1)<=0) return false;
    double v[1] = {0.0};
    H5LTread_dataset_double(f,path,v);
    need(finite(v[0]),path);
    x = v[0];
    return true;
}
inline bool get_int(hid_t f, char const * path, int & x)
{
    if (H5LTfind_dataset(f,path+1)<=0) return false;
    int v[1] = {0};
    H5LTread_dataset_int(f,path,v);
    x = v[0];
    return true;
}
inline bool get_long(hid_t f, char const * path, long & x)
{
    if (H5LTfind_dataset(f,path+1)<=0) return false;
    long v[1] = {0};
    H5LTread_dataset_long(f,path,v);
    x = v[0];
    return true;
}

inline void Domain::AssignPersistentIds()
{
    std::set<uint64_t> ids;
    for (auto * p:Particles)
    {
        if (p->PersistentId)
        {
            need(ids.insert(p->PersistentId).second,"duplicate particle lifetime ID");
            need(p->PersistentId<UINT64_MAX,"particle ID exhausted");
            NextPersistentId = std::max(NextPersistentId,p->PersistentId+1);
        }
    }
    for (auto * p:Particles)
    {
        if (!p->PersistentId)
        {
            need(NextPersistentId<UINT64_MAX,"particle ID exhausted");
            p->PersistentId = NextPersistentId++;
        }
    }
}

// Written next to the ordinary particle dump of Domain::Save().
inline void Domain::SaveRestartState(hid_t f)
{
    // The file carries the lifetime ids, so they must exist before they are written.
    AssignPersistentIds();
    put_int   (f,"/RestartVersion",1);
    put_double(f,"/Dt",Dt);
    put_double(f,"/Alpha",Alpha);
    put_double(f,"/Beta",Beta);
    put_double(f,"/Evis",Evis);
    put_double(f,"/Efric",Efric);
    put_double(f,"/Wext",Wext);
    put_double(f,"/ThermostatInteractionRange",ThermostatInteractionRange);
    put_long  (f,"/NextPersistentId",(long)NextPersistentId);
    put_int   (f,"/ContactLaw",(int)ContactLaw);
    put_int   (f,"/SphereCoulombMode",(int)SphereCoulombMode);
    put_int   (f,"/RotPar",RotPar?1:0);
    put_int   (f,"/SphereTensileCutoff",SphereTensileCutoff?1:0);
    put_int   (f,"/SphereFirstContactCorrection",SphereFirstContactCorrection?1:0);
    put_int   (f,"/UseVelocityVerlet",UseVelocityVerlet?1:0);
    put_int   (f,"/SphereCoulombModeCpuOnlyWarned",SphereCoulombModeCpuOnlyWarned?1:0);
    // Whether the contact decomposition was being exported: it selects the kernel
    // variant on CUDA, so a resumed run must keep writing the same contact output.
    put_int   (f,"/EnergyBalance",EnergyBalance?1:0);

#ifdef USE_CUDA
    // The device owns the current force, torque and accelerations; DnLoadDevice does not
    // carry all of them back, so mirror them here before writing.  A report taken after
    // Load() then reads the same values the running domain had.
    if (bParticlesCU.size()==Particles.Size())
    {
        // Thrust copies a device_vector into a host_vector with an assignment.
        thrust::host_vector<ParticleCU>    ps = bParticlesCU;
        thrust::host_vector<DynParticleCU> ds = bDynParticlesCU;
        for (size_t i=0;i<Particles.Size();i++)
        {
            Particles[i]->F = Vec3_t(ds[i].F.x,ds[i].F.y,ds[i].F.z);
            Particles[i]->T = Vec3_t(ps[i].T.x,ps[i].T.y,ps[i].T.z);
        }
        if (bA.size()==Particles.Size())
        {
            thrust::host_vector<real3> aa = bA;
            A.Resize(Particles.Size());
            for (size_t i=0;i<Particles.Size();i++)
            {
                A[i] = Vec3_t(aa[i].x,aa[i].y,aa[i].z);
            }
        }
        if (bWdot.size()==Particles.Size())
        {
            thrust::host_vector<real3> ww = bWdot;
            Wdot.Resize(Particles.Size());
            for (size_t i=0;i<Particles.Size();i++)
            {
                Wdot[i] = Vec3_t(ww[i].x,ww[i].y,ww[i].z);
            }
        }
    }
#endif
    // The last force evaluation plus the accelerations the velocity-Verlet upload needs
    // before its first step.
    size_t const NPp = Particles.Size();
    if (NPp>0)
    {
        double * ft = new double[12*NPp];
        for (size_t i=0;i<NPp;i++)
        {
            Particle * p = Particles[i];
            ft[12*i+0]=p->F(0);    ft[12*i+1]=p->F(1);     ft[12*i+2]=p->F(2);
            ft[12*i+3]=p->T(0);    ft[12*i+4]=p->T(1);     ft[12*i+5]=p->T(2);
            ft[12*i+6]=i<A.Size()?A[i](0):0.0;
            ft[12*i+7]=i<A.Size()?A[i](1):0.0;
            ft[12*i+8]=i<A.Size()?A[i](2):0.0;
            ft[12*i+9]   =i<Wdot.Size()?Wdot[i](0):0.0;
            ft[12*i+10]=i<Wdot.Size()?Wdot[i](1):0.0;
            ft[12*i+11]=i<Wdot.Size()?Wdot[i](2):0.0;
        }
        hsize_t d[2] = {NPp,12};
        H5LTmake_dataset_double(f,"/RestartForce",2,d,ft);
        delete [] ft;
    }

    // Lifetime ids, so a restart keeps the identity of particles that were added or
    // removed during the run instead of renumbering all of them.
    size_t const N = Particles.Size();
    if (N>0)
    {
        long * ids = new long[N];
        for (size_t i=0;i<N;i++)
        {
            ids[i] = (long)Particles[i]->PersistentId;
        }
        hsize_t d[1] = {N};
        H5LTmake_dataset_long(f,"/RestartPersistentId",1,d,ids);
        delete [] ids;
    }
}

// Reads them back when present, so files written before this existed keep loading
// exactly as they did.
inline void Domain::LoadRestartState(hid_t f)
{
    int version = 0;
    need(get_int(f,"/RestartVersion",version) && version==1,"unsupported restart version");

    get_double(f,"/Dt",Dt);
    get_double(f,"/Alpha",Alpha);
    get_double(f,"/Beta",Beta);
    get_double(f,"/Evis",Evis);
    get_double(f,"/Efric",Efric);
    get_double(f,"/Wext",Wext);
    get_double(f,"/ThermostatInteractionRange",ThermostatInteractionRange);

    long next_id = 0;
    if (get_long(f,"/NextPersistentId",next_id))
    {
        need(next_id>0,"invalid lifetime id counter");
        NextPersistentId = (uint64_t)next_id;
    }
    int law = 0;
    if (get_int(f,"/ContactLaw",law))
    {
        need(law>=0 && law<=1,"unsupported contact law");
        ContactLaw = (size_t)law;
    }
    int mode = 0;
    if (get_int(f,"/SphereCoulombMode",mode))
    {
        need(mode>=0 && mode<=3,"unsupported Coulomb mode");
        SphereCoulombMode = (size_t)mode;
    }
    int flag = 0;
    if (get_int(f,"/RotPar",flag))
    {
        RotPar = (flag!=0);
    }
    if (get_int(f,"/SphereTensileCutoff",flag))
    {
        SphereTensileCutoff = (flag!=0);
    }
    if (get_int(f,"/SphereFirstContactCorrection",flag))
    {
        SphereFirstContactCorrection = (flag!=0);
    }
    if (get_int(f,"/UseVelocityVerlet",flag))
    {
        UseVelocityVerlet = (flag!=0);
    }
    if (get_int(f,"/SphereCoulombModeCpuOnlyWarned",flag))
    {
        SphereCoulombModeCpuOnlyWarned = (flag!=0);
    }
    if (get_int(f,"/EnergyBalance",flag))
    {
        SetEnergyBalance(flag!=0);
    }

    size_t const N = Particles.Size();
    if (N>0 && H5LTfind_dataset(f,"RestartForce")>0)
    {
        hsize_t dims[2] = {0,0};
        H5LTget_dataset_info(f,"RestartForce",dims,NULL,NULL);
        need(dims[1]==12 && dims[0]==N,"unexpected restart force width/count");
        double * ft = new double[12*N];
        H5LTread_dataset_double(f,"/RestartForce",ft);
        A.Resize(N);
        Wdot.Resize(N);
        for (size_t i=0;i<N;i++)
        {
            double const * v = ft+12*i;
            Particles[i]->F = Vec3_t(v[0],v[1],v[2]);
            Particles[i]->T = Vec3_t(v[3],v[4],v[5]);
            A[i]    = Vec3_t(v[6],v[7],v[8]);
            Wdot[i] = Vec3_t(v[9],v[10],v[11]);
        }
        delete [] ft;
    }
    if (N>0 && H5LTfind_dataset(f,"RestartPersistentId")>0)
    {
        long * ids = new long[N];
        H5LTread_dataset_long(f,"/RestartPersistentId",ids);
        std::set<uint64_t> seen;
        for (size_t i=0;i<N;i++)
        {
            need(ids[i]>0,"invalid lifetime id");
            Particles[i]->PersistentId = (uint64_t)ids[i];
            need(seen.insert(Particles[i]->PersistentId).second,"duplicate lifetime id");
        }
        delete [] ids;
        if (NextPersistentId<=*seen.rbegin())
        {
            NextPersistentId = *seen.rbegin()+1;
        }
    }
}

} // namespace DEM

#endif // MECHSYS_DEM_DOMAIN_H
