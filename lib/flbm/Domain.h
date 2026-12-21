/************************************************************************
 * MechSys - Open Library for Mechanical Systems                        *
 * Copyright (C) 2016 Sergio Galindo                                    *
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


#ifndef MECHSYS_FLBM_DOMAIN_H
#define MECHSYS_FLBM_DOMAIN_H

// Hdf5
#ifdef USE_HDF5
#include <hdf5.h>
#include <hdf5_hl.h>
#endif

// lbm.cuh is included in every build: its first block is the host+device D2Q9
// MRT arithmetic used by CollideMP_MRTD2Q9, and everything else in it is inside
// #ifdef USE_CUDA.
#include <mechsys/flbm/lbm.cuh>

// Std lib
#ifdef USE_OMP
#include <omp.h>
#endif

//STD
#include<iostream>

// Mechsys
#include <mechsys/linalg/matvec.h>
#include <mechsys/util/util.h>
#include <mechsys/util/numstreams.h>
#include <mechsys/util/stopwatch.h>
#include <mechsys/util/numstreams.h>

enum LBMethod
{
    D2Q5,     ///< 2D 5 velocities
    D2Q9,     ///< 2D 9 velocities
    D3Q15,    ///< 3D 15 velocities
    D3Q19,    ///< 3D 19 velocities
    //D3Q27     ///< 3D 27 velocities
};

enum LBMSolver
{
    NavierStokes,
    AdvectionDiffusion,
    PhaseFieldIce,
    PhaseField,
    ShallowWater,
};

//The collision operator a case selects through Domain::CollideMethod.  SRT is
//the single relaxation time (BGK) collide that Solve has always dispatched to,
//so it is the default.  The two MRT entries name their lattice scheme, like
//every other MRT symbol in the library: MRTD2Q9 is the D2Q9 pair and MRTD3Q15
//the D3Q15 one.  For a single fluid (Nl==1) Solve routes MRTD2Q9 to the single
//component entry CollideMRTD2Q9 / CollideMRTD2Q9_CU, for more layers to
//CollideMP_MRTD2Q9 / CollideMP_MRTD2Q9_CU; the two are the same operator and
//produce identical numbers at Nl==1.  Setting the collide pointers
//pCollide/pCollideCU explicitly still wins over this flag, so an installed
//callback is never silently replaced.
enum LBMCollide
{
    SRT,        ///< Single relaxation time: the built-in CollideSC/CollideMP (default)
    MRTD2Q9,    ///< Multiple relaxation time, D2Q9: CollideMRTD2Q9 (Nl==1) or CollideMP_MRTD2Q9 (+_CU)
    MRTD3Q15,   ///< Multiple relaxation time, D3Q15: CollideMRTD3Q15 (Nl==1) or CollideMP_MRTD3Q15 (+_CU)
};

namespace FLBM
{

inline size_t Pt2idx(iVec3_t iv, iVec3_t & Dim) // Calculates the index of the cell at coordinates iv for a cubic lattice of dimensions Dim
{
    return iv(0) + iv(1)*Dim(0) + iv(2)*Dim(0)*Dim(1);
}

inline void   idx2Pt(size_t n, iVec3_t & iv, iVec3_t & Dim) // Calculates the coordinates from the index
{
    iv(0) = n%Dim(0);
    iv(1) = (n/Dim(0))%(Dim(1));
    iv(2) = n/(Dim(0)*Dim(1));
}

class Domain
{
public:
	static const double   WEIGHTSD2Q5   [ 5]; ///< Weights for the equilibrium distribution functions (D2Q5)
	static const double   WEIGHTSD2Q9   [ 9]; ///< Weights for the equilibrium distribution functions (D2Q9)
	static const double   WEIGHTSD3Q15  [15]; ///< Weights for the equilibrium distribution functions (D3Q15)
	static const double   WEIGHTSD3Q19  [19]; ///< Weights for the equilibrium distribution functions (D3Q19)
	//static const double   WEIGHTSD3Q27  [27]; ///< Weights for the equilibrium distribution functions (D3Q27)
	static const Vec3_t   LVELOCD2Q5    [ 5]; ///< Local velocities (D2Q5) 
	static const Vec3_t   LVELOCD2Q9    [ 9]; ///< Local velocities (D2Q9) 
	static const Vec3_t   LVELOCD3Q15   [15]; ///< Local velocities (D3Q15)
	static const Vec3_t   LVELOCD3Q19   [19]; ///< Local velocities (D3Q19)
	//static const Vec3_t   LVELOCD3Q27   [27]; ///< Local velocities (D3Q27)
	static const size_t   OPPOSITED2Q5  [ 5]; ///< Opposite directions (D2Q5) 
	static const size_t   OPPOSITED2Q9  [ 9]; ///< Opposite directions (D2Q9) 
	static const size_t   OPPOSITED3Q15 [15]; ///< Opposite directions (D3Q15)
	static const size_t   OPPOSITED3Q19 [19]; ///< Opposite directions (D3Q19)
	//static const size_t   OPPOSITED3Q27 [27]; ///< Opposite directions (D3Q27)

    //typedefs
    typedef void (*ptDFun_t)  (Domain & Dom, void * UserData);                   ///< Setup/Report callback
    //A step stage that may replace a built-in pass.  It is a free function, not
    //a member pointer, so a case's own force/collide/stream needs no method on
    //Domain (with a member pointer only the library's own methods could be
    //installed), and the model state arrives in the argument instead of being
    //cast out of the domain.  Same shape as the DEM callbacks (lib/dem/domain.h
    //ptFun_t) and as ptDFun_t above.
    typedef void (*ptStage_t) (Domain & Dom, void * UserData);

    //Constructors
    Domain ()                    ///< Default constructor
    {
        Nproc         = 1;
    };
    Domain (LBMethod      Method, ///< Type of array, for example D2Q9
    Array<double>         nu,     ///< Viscosity for each fluid
    iVec3_t               Ndim,   ///< Cell divisions per side
    double                dx,     ///< Space spacing
    double                dt,     ///< Time step
    LBMSolver Solver=NavierStokes);    ///< The solver 

    //Special constructor with only one component, the parameters are the same as above
    Domain (LBMethod      Method, ///< Type of array, for example D2Q9
    double                nu,     ///< Viscosity for each fluid
    iVec3_t               Ndim,   ///< Cell divisions per side
    double                dx,     ///< Space spacing
    double                dt,     ///< Time step
    LBMSolver Solver=NavierStokes);    ///< The solver 

    //Methods
    void   SolidPhase(Vec3_t const & XC, double RC);                              ///< Same function as SolidDisk producing a solid sphere
    void   SolidCube (Vec3_t const & XC, double RC);                              ///< Add a solid cube with center XC and side LC
    void   ApplyForcesSC();                                                       ///< Apply the molecular forces for the single component case
    void   ApplyForcesSCSS();                                                     ///< Apply the molecular forces for the single component case with solid surfaces
    void   ApplyForcesMP();                                                       ///< Apply the molecular forces for the multiphase case
    void   ApplyForcesSCMP();                                                     ///< Apply the molecular forces for the both previous cases
    void   CollideSC();                                                           ///< The collide step of LBM for single component simulations
    void   CollideSCDEM();                                                        ///< The collide step of LBM for DEM coupling
    void   CollideMPM();                                                          ///< The collide step of LBM for MPM coupling
    void   CollideMP();                                                           ///< The collide step of LBM for multi phase simulations
    void   CollideMRTD2Q9();                                                      ///< The MRT collide step for single component simulations (D2Q9, Nl==1)
    void   CollideMP_MRTD2Q9();                                                   ///< The MRT collide step for multi phase simulations (D2Q9)
    void   CollideMP_MRTD3Q15();                                                  ///< The MRT collide step for multi phase simulations (D3Q15)
    void   CollideMRTD3Q15();                                                     ///< The MRT collide step for single component simulations (D3Q15, Nl==1)
    void   CollideEFS_SRT();                                                      ///< The collide step of LBM for enhanced forcing scheme
    void   StreamSC();                                                            ///< The stream step of LBM SC
    void   StreamMPM();                                                           ///< The stream step of LBM for MPM coupling
    void   StreamMP();                                                            ///< The stream step of LBM MP
    void   StreamEFS_SRT();                                                       ///< The strean step of LBM EFS
    void   VelDen();                                                              ///< Calculate density and velocity from the functions
    void   Initialize(size_t k, iVec3_t idx, double Rho, Vec3_t & Vel);           ///< Initialize each cell with a given density and velocity
    void   Initialize(iVec3_t idx, double Pre, double H, double Phi
            , Vec3_t & Vel);                                                      ///< Same as previous, but for the Phase Field Ice model
    void   Initialize(iVec3_t idx, double Pre, double Phi
            , Vec3_t & Vel);                                                      ///< Same as previous, but for the Phase Field model
    void   InitializeSW(iVec3_t idx, double H, Vec3_t & Vel);                     ///< Initialize each cell with a given height and velocity for SW
                                                                                  ///solver
    double Feq(size_t k, double Rho, Vec3_t & Vel);                               ///< The equilibrium function
    double FeqSW(size_t k, double H, Vec3_t & Vel);                               ///< The equilibrium function for SW solver
    void Solve(double Tf, double dtOut, ptDFun_t ptSetup=NULL, ptDFun_t ptReport=NULL,
    char const * FileKey=NULL, bool RenderVideo=true, size_t Nproc=1);            ///< Solve the Domain dynamics
    
    //Writing Methods
    void WriteXDMF         (char const * FileKey);                                ///< Write the domain data in xdmf file
    void WriteXDMF_DEM     (char const * FileKey);                                ///< Write the domain data in xdmf file for DEM simulations
    void Save(char const *FileKey);                                               ///< Save and Load pair for the LBM state
    void Load(char const *FileKey);
   
    //Methods for CUDA 
    #ifdef USE_CUDA
    void UpLoadDevice (size_t Nc = 1);                                            ///< Upload the buffers into the coprocessor device
    void DnLoadDevice (size_t Nc = 1);                                            ///< Download the buffers from the coprocessor device
    void CollideMRTD2Q9_CU ();                                                    ///< The CUDA mirror of CollideMRTD2Q9 (D2Q9, Nl==1)
    void CollideMP_MRTD2Q9_CU ();                                                 ///< The CUDA mirror of CollideMP_MRTD2Q9 (D2Q9)
    void CollideMP_MRTD3Q15_CU ();                                                ///< The CUDA mirror of CollideMP_MRTD3Q15 (D3Q15)
    void CollideMRTD3Q15_CU ();                                                   ///< The CUDA mirror of CollideMRTD3Q15 (D3Q15, Nl==1)
    #endif
    
    #ifdef USE_OMP
    omp_lock_t      lck;                      ///< to protect variables in multithreading
    #endif

    //Data
    LBMSolver     Solver;                      ///< What type of solver is used in LBM
    double *****  F;                           ///< The array containing the individual functions with the order of the lattice, the x,y,z coordinates and the order of the function.
    double *****  Ftemp;                       ///< A similar array to hold provitional data
    double ****   Omeis;                       ///< An array for collision detection
    bool   ****   IsSolid;                     ///< An array of bools with an identifier to see if the cell is a solid cell
    bool   ***    Inside;                      ///< An array of bools with an identifier to check if the cell is inside a solid
    int    ***    DEMInside;                   ///< An array of indexes of DEM particles signalign if the cell is inside a particle or not
    Vec3_t ****   Vel;                         ///< The fluid velocities
    Vec3_t ****   BForce;                      ///< Body Force for each cell
    double ****   Rho;                         ///< The fluid densities
    double ***    Gamma;                       ///< Information on the overlapping volume fraction
    double ***    Gammaf;                      ///< Information on the prescribed overlapping volume fraction
    double *      Tau;                         ///< The characteristic time of the lattice
    //Shallow Water parameters
    double        g;                           ///< Gravity for SW
    //Shan Chen model parameters
    double *      G;                           ///< The attractive constant for multiphase simulations
    double *      Gs;                          ///< The attractive constant for solid phase
    double *      Psi;                         ///< Parameters for the Shan Chen pseudo potential
    double *      Rhoref;                      ///< Parameters for the Shan Chen pseudo potential
    double        Gmix;                        ///< The mixing constant for multicomponent simulations
    //User passes.  Each hook replaces the built-in pass of the same name and
    //receives Dom.UserData as its context.  A hook must do exactly what the
    //built-in it replaces does:
    //  CPU : the built-in collide and stream write Ftemp and then swap
    //        F/Ftemp themselves, so a CPU hook owns its own swap;
    //  CUDA: the built-in launches write pFtemp and Solve swaps pF/pFtemp
    //        around them, so a CUDA hook must not swap.
    //pStep, when set, replaces the whole NavierStokes step (force, collide,
    //swap, stream) and then owns every swap on both backends; on CUDA it must
    //leave the post-step populations in Dom.pF.  On CUDA it only fires for
    //Solver==NavierStokes; the CPU branch has no solver dispatch of its own, so
    //there it replaces the step for every solver, exactly like the built-in.
    //Precedence: pStep, then pForce/pCollide/pStream individually, then the
    //built-in dispatch; NULL everywhere reproduces the old library.
    ptStage_t     pForce         = NULL;       ///< Force pass; NULL selects ApplyForcesSC/SCSS/MP/SCMP
    ptStage_t     pCollide       = NULL;       ///< Collide pass; NULL selects CollideSC/CollideMP or CollideMethod
    ptStage_t     pStream        = NULL;       ///< Stream pass, including the Rho/Vel/BForce update; NULL selects StreamSC/StreamMP
    ptStage_t     pStep          = NULL;       ///< Whole-step pass; when set it replaces pForce/pCollide/pStream
    #ifdef USE_CUDA
    ptStage_t     pForceCU       = NULL;       ///< CUDA force pass; NULL selects cudaApplyForcesSC/SCMP
    ptStage_t     pCollideCU     = NULL;       ///< CUDA collide pass; NULL selects LaunchCollideSC/LaunchCollideMP or CollideMethod
    ptStage_t     pStreamCU      = NULL;       ///< CUDA stream pass; NULL selects LaunchFusedStreamMacro
    ptStage_t     pStepCU        = NULL;       ///< CUDA whole-step pass
    #endif
    //The collision operator (see the note above the collide dispatch in Solve).
    //Three ways to select it, in order of precedence:
    //  1. pCollide / pCollideCU, a user callback; non-NULL always wins;
    //  2. CollideMethod, the plain switch: SRT (default) or MRT;
    //  3. nothing, which is the same as SRT.
    //SRT is the built-in CollideSC/CollideMP (and cudaCollideSC/cudaCollideMP);
    //MRT is the D2Q9 nine moment operator for Nl<=3, i.e. CollideMRTD2Q9 for one
    //fluid and CollideMP_MRTD2Q9 above that (D3Q15 has its own MRTD3Q15 with the
    //same split: CollideMRTD3Q15 for one fluid, CollideMP_MRTD3Q15 above it).
    //These defaults are written here, not in the constructors, so that every
    //constructor (present and future) agrees on them.
    LBMCollide    CollideMethod  = SRT;        ///< Collision operator: SRT (built-in, default) or MRT (D2Q9)
    //Parameters of the MRT collision (CollideMP_MRTD2Q9 and its CUDA mirror).  The
    //defaults are the ones used by the multicomponent pseudopotential MRT
    //study this port comes from: s_rho = s_j = 1, s_e = s_sai = 1.1, s_q = 1.5,
    //with both model source terms switched off until the user sets them.
    double        s_rho          = 1.0;        ///< Relaxation rate of the density moment
    double        s_e            = 1.1;        ///< Relaxation rate of the energy moment
    double        s_sai          = 1.1;        ///< Relaxation rate of the energy square moment
    double        s_j            = 1.0;        ///< Relaxation rate of both momentum moments
    double        s_q            = 1.5;        ///< Relaxation rate of both energy flux moments
    double        s_pi           = 1.0;        ///< D3Q15 only: rate of the third order moment Txyz = c_x c_y c_z (the legacy D3Q15 MRT used 8(2-1/tau)/(8-1/tau))
    bool          MRTVelShift    = false;      ///< MRT: add dt F/(2 rho) to the equilibrium velocity (the reference scheme's Eq. 11) instead of relying on s_j alone
    bool          PosLim         = true;       ///< MRT D2Q9: positivity limiter (default); scales the collision delta and zero-clamps residual negative candidates
    //Extra moment space sources of the MRT collide.  They are data, not a pass:
    //the model fills them in its own force (or step) pass, which Solve always
    //runs before the collide, so no separate source callback is needed.
    //Two channels, because the reference scheme uses both kinds:
    //  MRTFrc  extra force moments.  They join the Guo source inside the
    //          (I-S/2) factor, so the caller writes the moment and not a rate
    //          (the reference scheme's forcing correction, its Eq. 14).
    //  MRTSrc  extra source moments, integrated as the caller writes them, with
    //          no relaxation of this routine's making (the reference scheme's
    //          surface tension source, its Eq. 23).
    double *      MRTFrc         = NULL;       ///< Extra force moments inside the (I-S/2) factor, moment major: k*Nl*Ncells + il*Ncells + ic, Nneigh per cell (NOT the population order, which is (il*Nneigh+k)*Ncells+ic)
    double *      MRTSrc         = NULL;       ///< Extra source moments outside that factor, same moment major layout
    #ifdef USE_CUDA
    real  *       pMRTFrc        = NULL;       ///< Device mirror of MRTFrc
    real  *       pMRTSrc        = NULL;       ///< Device mirror of MRTSrc
    #endif
    //Phase Field for Ice parameters 0 solid 1 liquid 2 gas                                             
    double        rho[3];                      ///< Density of the phases
    double        cap[3];                      ///< Heat capcity for each phase
    double        kap[3];                      ///< heat conductivity for each phase    
    double        thick;                       ///< thickness of the phase field interfase;
    double        sigma;                       ///< surface tension of the interfase
    double        Ts;                          ///< Solidus temperature
    double        Tl;                          ///< Liquidus temperature
    double        L;                           ///< Latent heat
    
    size_t const  * Op;                        ///< An array containing the indexes of the opposite direction for bounce back conditions
    double const  *  W;                        ///< An array with the direction weights
    double *      EEk;                         ///< Diadic product of the velocity vectors
    Vec3_t const  *  C;                        ///< The array of lattice velocities
    size_t        Nneigh;                      ///< Number of Neighbors, depends on the scheme
    double        dt;                          ///< Time Step
    double        dx;                          ///< Grid size
    double        Cs;                          ///< Lattice Velocity
    bool          IsFirstTime;                 ///< Bool variable checking if it is the first time function Setup is called
    iVec3_t       Ndim;                        ///< Lattice Dimensions
    size_t        Ncells;                      ///< Number of cells
    size_t        Nproc;                       ///< Number of processors for openmp
    size_t        Nthread;                     ///< Number of CUDA threads
    size_t        idx_out;                     ///< The discrete time step for output
    String        FileKey;                     ///< File Key for output files
    void *        UserData;                    ///< User Data
    size_t        Step;                        ///< Lenght of averaging cube to save data
    double        Time;                        ///< Simulation time variable
    size_t        Nl;                          ///< Number of lattices (fluids)
    double        Sc;                          ///< Smagorinsky constant
    Array<String> Rhonames;                    ///< Array of strings for xdmf files                                          

    //Array for pair calculation
    size_t       NCellPairs;                  ///< Number of cell pairs
    iVec3_t   *  CellPairs;                   ///< Pairs of cells for molecular force calculation
                                              
    //Speed up ignoring deep solid boundaries data set
    #ifdef IGNORESOLID
    Array<size_t> ValidNodes;
    #endif

    #ifdef USE_CUDA
    thrust::device_vector<real>      bF;                      ///< Buffer with the distribution functions
    thrust::device_vector<real>      bFtemp;                  ///< Buffer with the distribution functions temporal
    thrust::device_vector<bool>      bIsSolid;                ///< Buffer with the solid bool information
    thrust::device_vector<real3>     bBForce;                 ///< Buffer with the body forces
    thrust::device_vector<real3>     bVel;                    ///< Buffer with the cell velocities
    thrust::device_vector<real>      bRho;                    ///< Buffer with the cell densities
    thrust::device_vector<uint3>     bCellPairs;              ///< Pairs of cells for molecular force calculation
    //thrust::device_vector<lbm_aux>   blbmaux;                 ///< Buffer with the structure containing generic lbm information
    real                           * pF;                      ///< Pointer to Buffer with the distribution functions
    real                           * pFtemp;                  ///< Pointer to Buffer with the distribution functions temporal
    bool                           * pIsSolid;                ///< Pointer to Buffer with the solid bool information
    real3                          * pBForce;                 ///< Pointer to Buffer with the body forces
    real3                          * pVel;                    ///< Pointer to Buffer with the cell velocities
    real                           * pRho;                    ///< Pointer to Buffer with the cell densities
    uint3                          * pCellPairs;              ///< 
    lbm_aux                        * plbmaux;                 ///< Pointer to Buffer with the structure containing generic lbm information
    #endif
};

inline Domain::Domain(LBMethod TheMethod, Array<double> nu, iVec3_t TheNdim, double Thedx, double Thedt, LBMSolver TheSolver)
{
    Util::Stopwatch stopwatch;
    printf("\n%s--- Initializing LBM Domain --------------------------------------------%s\n",TERM_CLR1,TERM_RST);
    if (nu.Size()==0) throw new Fatal("LBM::Domain: Declare at leat one fluid please");
    if (TheNdim(2) >1&&(TheMethod==D2Q9 ||TheMethod==D2Q5 ))  throw new Fatal("LBM::Domain: D2Q9 scheme does not allow for a third dimension, please set Ndim(2)=1 or change to D3Q15");
    if (TheNdim(2)==1&&(TheMethod==D3Q15||TheMethod==D3Q19))  throw new Fatal("LBM::Domain: Ndim(2) is 1. Either change the method to D2Q9 or increase the z-dimension");
   
    if (TheMethod==D2Q5)
    {
        Nneigh = 5;
        W      = WEIGHTSD2Q5;
        C      = LVELOCD2Q5;
        Op     = OPPOSITED2Q5;
    }
    if (TheMethod==D2Q9)
    {
        Nneigh = 9;
        W      = WEIGHTSD2Q9;
        C      = LVELOCD2Q9;
        Op     = OPPOSITED2Q9;
    }
    if (TheMethod==D3Q15)
    {
        Nneigh = 15;
        W      = WEIGHTSD3Q15;
        C      = LVELOCD3Q15;
        Op     = OPPOSITED3Q15;
    }
    if (TheMethod==D3Q19)
    {
        Nneigh = 19;
        W      = WEIGHTSD3Q19;
        C      = LVELOCD3Q19;
        Op     = OPPOSITED3Q19;
    }
    

    Time        = 0.0;
    dt          = Thedt;
    dx          = Thedx;
    Cs          = dx/dt;
    Step        = 1;
    Sc          = 0.17;
    Nl          = nu.Size();
    Ndim        = TheNdim;
    Ncells      = Ndim(0)*Ndim(1)*Ndim(2);
    NCellPairs  = 0;
    Nthread     = 256;
    Nproc       = 1;
    IsFirstTime = true;
    Gamma       = NULL;
    Gammaf      = NULL;
    Omeis       = NULL;
    Rhonames.Resize(Nl);
    Solver = TheSolver;

    if (Solver==AdvectionDiffusion)
    {
        Rhonames[0].Printf("Density");
        Rhonames[1].Printf("Concentration");
    }

    if (Solver==PhaseField)
    {
        Rhonames[0].Printf("Pressure");
        Rhonames[1].Printf("Phase");
        rho[0] = 1.0;
        rho[1] = 1.0;
        thick  = 4.0;
        sigma  = 1.0;
    }

    if (Solver==PhaseFieldIce)
    {
        Rhonames[0].Printf("Pressure");
        Rhonames[1].Printf("Phase");
        Rhonames[2].Printf("Enthalpy");

        rho[0] = 1.0;
        rho[1] = 1.0;
        rho[2] = 1.0;
        cap[0] = 1.0;
        cap[1] = 1.0;
        cap[2] = 1.0;
        kap[0] = 1.0;
        kap[1] = 1.0;
        kap[2] = 1.0;
        thick  = 4.0;
        sigma  = 1.0;
        Ts     = 0.8;
        Tl     = 1.0;
        L      = 1.0;
    }


    Tau    = new double [Nl];

    if (Solver==NavierStokes)
    {
        G      = new double [Nl];
        Gs     = new double [Nl];
        Rhoref = new double [Nl];
        Psi    = new double [Nl];
        Gmix= 0.0;
    }

    F       = new double **** [Nl];
    Ftemp   = new double **** [Nl];
    Vel     = new Vec3_t ***  [Nl];
    BForce  = new Vec3_t ***  [Nl];
    Rho     = new double ***  [Nl];
    IsSolid = new bool   ***  [Nl];
    for (size_t i=0;i<Nl;i++)
    {
        Tau     [i]    = 3.0*nu[i]*dt/(dx*dx)+0.5;
        if (Solver==NavierStokes) 
        {
            G       [i]    = 0.0;
            Gs      [i]    = 0.0;
            Rhoref  [i]    = 200.0;
            Psi     [i]    = 4.0;
            Rhonames[i].Printf("Density_%d",i);
        }
        F       [i]    = new double *** [Ndim(0)];
        Ftemp   [i]    = new double *** [Ndim(0)];
        Vel     [i]    = new Vec3_t **  [Ndim(0)];
        BForce  [i]    = new Vec3_t **  [Ndim(0)];
        Rho     [i]    = new double **  [Ndim(0)];
        IsSolid [i]    = new bool   **  [Ndim(0)];

        for (size_t nx=0;nx<Ndim(0);nx++)
        {
            F       [i][nx]    = new double ** [Ndim(1)];
            Ftemp   [i][nx]    = new double ** [Ndim(1)];
            Vel     [i][nx]    = new Vec3_t *  [Ndim(1)];
            BForce  [i][nx]    = new Vec3_t *  [Ndim(1)];
            Rho     [i][nx]    = new double *  [Ndim(1)];
            IsSolid [i][nx]    = new bool   *  [Ndim(1)];
            for (size_t ny=0;ny<Ndim(1);ny++)
            {
                F       [i][nx][ny]    = new double * [Ndim(2)];
                Ftemp   [i][nx][ny]    = new double * [Ndim(2)];
                Vel     [i][nx][ny]    = new Vec3_t   [Ndim(2)];
                BForce  [i][nx][ny]    = new Vec3_t   [Ndim(2)];
                Rho     [i][nx][ny]    = new double   [Ndim(2)];
                IsSolid [i][nx][ny]    = new bool     [Ndim(2)];
                for (size_t nz=0;nz<Ndim(2);nz++)
                {
                    F    [i][nx][ny][nz]    = new double [Nneigh];
                    Ftemp[i][nx][ny][nz]    = new double [Nneigh];
                    IsSolid[i][nx][ny][nz]  = false;
                    for (size_t nn=0;nn<Nneigh;nn++)
                    {
                        F    [i][nx][ny][nz][nn] = 0.0;
                        Ftemp[i][nx][ny][nz][nn] = 0.0;
                    }
                }
            }
        }
    }


    EEk = new double [Nneigh];
    for (size_t k=0;k<Nneigh;k++)
    {
        EEk[k]    = 0.0;
        for (size_t n=0;n<3;n++)
        for (size_t m=0;m<3;m++)
        {
            EEk[k] += fabs(C[k][n]*C[k][m]);
        }
    }

    printf("%s  Num of cells   = %zd%s\n",TERM_CLR2,Nl*Ncells,TERM_RST);
    printf("%s  Num of cells x = %zd%s\n",TERM_CLR2,Ndim(0)  ,TERM_RST);
    printf("%s  Num of cells y = %zd%s\n",TERM_CLR2,Ndim(1)  ,TERM_RST);
    printf("%s  Num of cells z = %zd%s\n",TERM_CLR2,Ndim(2)  ,TERM_RST);
#ifdef USE_OMP
    omp_init_lock(&lck);
#endif
}

inline Domain::Domain(LBMethod TheMethod, double Thenu, iVec3_t TheNdim, double Thedx, double Thedt, LBMSolver TheSolver)
{
    Array<double> nu(1);
    nu[0] = Thenu;
    
    Util::Stopwatch stopwatch;
    printf("\n%s--- Initializing LBM Domain --------------------------------------------%s\n",TERM_CLR1,TERM_RST);
    if (nu.Size()==0) throw new Fatal("LBM::Domain: Declare at leat one fluid please");
    if (TheNdim(2) >1&&(TheMethod==D2Q9 ||TheMethod==D2Q5 ))  throw new Fatal("LBM::Domain: D2Q9 scheme does not allow for a third dimension, please set Ndim(2)=1 or change to D3Q15");
    if (TheNdim(2)==1&&(TheMethod==D3Q15||TheMethod==D3Q19))  throw new Fatal("LBM::Domain: Ndim(2) is 1. Either change the method to D2Q9 or increase the z-dimension");
   
    if (Nl==1&&Solver==AdvectionDiffusion) throw new Fatal ("FLBM::Solve: AdvectionDiffusion solver needs two LBM layers");


    Time        = 0.0;
    dt          = Thedt;
    dx          = Thedx;
    Cs          = dx/dt;
    Step        = 1;
    Sc          = 0.17;
    Nl          = 1;
    Ndim        = TheNdim;
    Ncells      = Ndim(0)*Ndim(1)*Ndim(2);
    NCellPairs  = 0;
    Nthread     = 256;
    Nproc       = 1;
    IsFirstTime = true;
    Gamma       = NULL;
    Gammaf      = NULL;
    Omeis       = NULL;
    Rhonames.Resize(Nl);
    Solver = TheSolver;

    if (TheMethod==D2Q5)
    {
        Nneigh = 5;
        W      = WEIGHTSD2Q5;
        C      = LVELOCD2Q5;
        Op     = OPPOSITED2Q5;
    }
    if (TheMethod==D2Q9)
    {
        Nneigh = 9;
        W      = WEIGHTSD2Q9;
        C      = LVELOCD2Q9;
        Op     = OPPOSITED2Q9;
    }
    if (TheMethod==D3Q15)
    {
        Nneigh = 15;
        W      = WEIGHTSD3Q15;
        C      = LVELOCD3Q15;
        Op     = OPPOSITED3Q15;
    }
    if (TheMethod==D3Q19)
    {
        Nneigh = 19;
        W      = WEIGHTSD3Q19;
        C      = LVELOCD3Q19;
        Op     = OPPOSITED3Q19;
    }
    
    if (Solver==ShallowWater)
    {
        Rhonames[0].Printf("Height");
        rho[0] = 1.0;
        cap[0] = 1.0;
        g      = 1.0;
        if (TheMethod!=D2Q9) throw new Fatal("ShallowWater solver only works with velocity configuration D2Q9");
    }


    Tau    = new double [Nl];
    G      = new double [Nl];
    Gs     = new double [Nl];
    Rhoref = new double [Nl];
    Psi    = new double [Nl];
    Gmix   = 0.0;

    F       = new double **** [Nl];
    Ftemp   = new double **** [Nl];
    Vel     = new Vec3_t ***  [Nl];
    BForce  = new Vec3_t ***  [Nl];
    Rho     = new double ***  [Nl];
    IsSolid = new bool   ***  [Nl];

    for (size_t i=0;i<Nl;i++)
    {
        Tau     [i]    = 3.0*nu[i]*dt/(dx*dx)+0.5;
        F       [i]    = new double *** [Ndim(0)];
        Ftemp   [i]    = new double *** [Ndim(0)];
        Vel     [i]    = new Vec3_t **  [Ndim(0)];
        BForce  [i]    = new Vec3_t **  [Ndim(0)];
        Rho     [i]    = new double **  [Ndim(0)];
        IsSolid [i]    = new bool   **  [Ndim(0)];
        if (Solver==NavierStokes)
        {
            G       [i]    = 0.0;
            Gs      [i]    = 0.0;
            Rhoref  [i]    = 200.0;
            Psi     [i]    = 4.0;
            Rhonames[i].Printf("Density_%d",i);
        }
        for (size_t nx=0;nx<Ndim(0);nx++)
        {
            F       [i][nx]    = new double ** [Ndim(1)];
            Ftemp   [i][nx]    = new double ** [Ndim(1)];
            Vel     [i][nx]    = new Vec3_t *  [Ndim(1)];
            BForce  [i][nx]    = new Vec3_t *  [Ndim(1)];
            Rho     [i][nx]    = new double *  [Ndim(1)];
            IsSolid [i][nx]    = new bool   *  [Ndim(1)];
            for (size_t ny=0;ny<Ndim(1);ny++)
            {
                F       [i][nx][ny]    = new double * [Ndim(2)];
                Ftemp   [i][nx][ny]    = new double * [Ndim(2)];
                Vel     [i][nx][ny]    = new Vec3_t   [Ndim(2)];
                BForce  [i][nx][ny]    = new Vec3_t   [Ndim(2)];
                Rho     [i][nx][ny]    = new double   [Ndim(2)];
                IsSolid [i][nx][ny]    = new bool     [Ndim(2)];
                for (size_t nz=0;nz<Ndim(2);nz++)
                {
                    F    [i][nx][ny][nz]    = new double [Nneigh];
                    Ftemp[i][nx][ny][nz]    = new double [Nneigh];
                    IsSolid[i][nx][ny][nz]  = false;
                    for (size_t nn=0;nn<Nneigh;nn++)
                    {
                        F    [i][nx][ny][nz][nn] = 0.0;
                        Ftemp[i][nx][ny][nz][nn] = 0.0;
                    }
                }
            }
        }
    }


    EEk = new double [Nneigh];
    for (size_t k=0;k<Nneigh;k++)
    {
        EEk[k]    = 0.0;
        for (size_t n=0;n<3;n++)
        for (size_t m=0;m<3;m++)
        {
            EEk[k] += fabs(C[k][n]*C[k][m]);
        }
    }

    printf("%s  Num of cells   = %zd%s\n",TERM_CLR2,Nl*Ncells,TERM_RST);
    printf("%s  Num of cells x = %zd%s\n",TERM_CLR2,Ndim(0)  ,TERM_RST);
    printf("%s  Num of cells y = %zd%s\n",TERM_CLR2,Ndim(1)  ,TERM_RST);
    printf("%s  Num of cells z = %zd%s\n",TERM_CLR2,Ndim(2)  ,TERM_RST);
#ifdef USE_OMP
    omp_init_lock(&lck);
#endif
}

inline void Domain::WriteXDMF(char const * FileKey)
{
    String fn(FileKey);
    fn.append(".h5");
    hid_t     file_id;
    file_id = H5Fcreate(fn.CStr(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    size_t  Nx = Ndim[0]/Step;
    size_t  Ny = Ndim[1]/Step;
    size_t  Nz = Ndim[2]/Step;

    for (size_t j=0;j<Nl;j++)
    {
        // Creating data sets
        double * Density   = new double[  Nx*Ny*Nz];
        double * Gammap    = new double[  Nx*Ny*Nz];
        double * Vvec      = new double[3*Nx*Ny*Nz];

        size_t i=0;
        for (size_t m=0;m<Ndim(2);m+=Step)
        for (size_t l=0;l<Ndim(1);l+=Step)
        for (size_t n=0;n<Ndim(0);n+=Step)
        {
            double rho    = 0.0;
            double gamma  = 0.0;
            Vec3_t vel    = OrthoSys::O;

            for (size_t ni=0;ni<Step;ni++)
            for (size_t li=0;li<Step;li++)
            for (size_t mi=0;mi<Step;mi++)
            {
                rho    += Rho    [j][n+ni][l+li][m+mi];
                gamma  += IsSolid[j][n+ni][l+li][m+mi] ? 1.0: 0.0;
                vel    += Vel    [j][n+ni][l+li][m+mi];
            }
            rho  /= Step*Step*Step;
            gamma/= Step*Step*Step;
            vel  /= Step*Step*Step;
            Density [i]  = (double) rho;
            Gammap  [i]  = (double) gamma;
            Vvec[3*i  ]  = (double) vel(0);
            Vvec[3*i+1]  = (double) vel(1);
            Vvec[3*i+2]  = (double) vel(2);
            i++;
        }
        
        //Writing data to h5 file
        hsize_t dims[1];
        dims[0] = Nx*Ny*Nz;
        String dsname;
        dsname = Rhonames[j];
        H5LTmake_dataset_double(file_id,dsname.CStr(),1,dims,Density );
        if (j==0)
        {
            dsname.Printf("Gamma");
            H5LTmake_dataset_double(file_id,dsname.CStr(),1,dims,Gammap  );
        }
        dims[0] = 3*Nx*Ny*Nz;
        dsname.Printf("Velocity_%d",j);
        H5LTmake_dataset_double(file_id,dsname.CStr(),1,dims,Vvec    );
        // The grid dimensions are one set per file, not one per layer.  Writing them
        // inside the layer loop makes HDF5 report "name already exists" for every
        // layer beyond the first (Nl>1), which is noise, not a data problem.
        if (j==0)
        {
            dims[0] = 1;
            int N[1];
            N[0] = Nx;
            dsname.Printf("Nx");
            H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,N);
            N[0] = Ny;
            dsname.Printf("Ny");
            H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,N);
            N[0] = Nz;
            dsname.Printf("Nz");
            H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,N);
        }

        delete [] Density ;
        delete [] Gammap  ;
        delete [] Vvec    ;
    }

    //Closing the file
    H5Fflush(file_id,H5F_SCOPE_GLOBAL);
    H5Fclose(file_id);

	// Writing xmf fil
    std::ostringstream oss;

    //std::cout << "2" << std::endl;

    if (Ndim(2)==1)
    {
        oss << "<?xml version=\"1.0\" ?>\n";
        oss << "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n";
        oss << "<Xdmf Version=\"2.0\">\n";
        oss << " <Domain>\n";
        oss << "   <Grid Name=\"mesh1\" GridType=\"Uniform\">\n";
        oss << "     <Topology TopologyType=\"2DCoRectMesh\" Dimensions=\"" << Ndim(1) << " " << Ndim(0) << "\"/>\n";
        oss << "     <Geometry GeometryType=\"ORIGIN_DXDY\">\n";
        oss << "       <DataItem Format=\"XML\" NumberType=\"Float\" Dimensions=\"2\"> 0.0 0.0\n";
        oss << "       </DataItem>\n";
        oss << "       <DataItem Format=\"XML\" NumberType=\"Float\" Dimensions=\"2\"> 1.0 1.0\n";
        oss << "       </DataItem>\n";
        oss << "     </Geometry>\n";
        for (size_t j=0;j<Nl;j++)
        {
        oss << "     <Attribute Name=\"" << Rhonames[j] << "\" AttributeType=\"Scalar\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Ndim(0) << " " << Ndim(1) << " " << Ndim(2) << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/" << Rhonames[j] << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        oss << "     <Attribute Name=\"Velocity_" << j << "\" AttributeType=\"Vector\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Ndim(0) << " " << Ndim(1) << " " << Ndim(2) << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Velocity_" << j << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        }
        oss << "     <Attribute Name=\"Gamma\" AttributeType=\"Scalar\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Ndim(0) << " " << Ndim(1) << " " << Ndim(2) << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Gamma\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        oss << "   </Grid>\n";
        oss << " </Domain>\n";
        oss << "</Xdmf>\n";
    }
    
    else
    {
        oss << "<?xml version=\"1.0\" ?>\n";
        oss << "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n";
        oss << "<Xdmf Version=\"2.0\">\n";
        oss << " <Domain>\n";
        oss << "   <Grid Name=\"LBM_Mesh\" GridType=\"Uniform\">\n";
        oss << "     <Topology TopologyType=\"3DCoRectMesh\" Dimensions=\"" << Nz << " " << Ny << " " << Nx << "\"/>\n";
        oss << "     <Geometry GeometryType=\"ORIGIN_DXDYDZ\">\n";
        oss << "       <DataItem Format=\"XML\" NumberType=\"Float\" Dimensions=\"3\"> 0.0 0.0 0.0\n";
        oss << "       </DataItem>\n";
        oss << "       <DataItem Format=\"XML\" NumberType=\"Float\" Dimensions=\"3\"> " << Step*dx << " " << Step*dx  << " " << Step*dx  << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Geometry>\n";
        for (size_t j=0;j<Nl;j++)
        {
        oss << "     <Attribute Name=\"" << Rhonames[j] << "\" AttributeType=\"Scalar\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Nz << " " << Ny << " " << Nx << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/" << Rhonames[j] << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        oss << "     <Attribute Name=\"Velocity_" << j << "\" AttributeType=\"Vector\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Nz << " " << Ny << " " << Nx << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Velocity_" << j << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        }
        oss << "     <Attribute Name=\"Gamma\" AttributeType=\"Scalar\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Nz << " " << Ny << " " << Nx << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Gamma\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        oss << "   </Grid>\n";
        oss << " </Domain>\n";
        oss << "</Xdmf>\n";
    }
    fn = FileKey;
    fn.append(".xmf");
    std::ofstream of(fn.CStr(), std::ios::out);
    of << oss.str();
    of.close();

}

inline void Domain::WriteXDMF_DEM(char const * FileKey)
{
    String fn(FileKey);
    fn.append(".h5");
    hid_t     file_id;
    file_id = H5Fcreate(fn.CStr(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    size_t  Nx = Ndim[0]/Step;
    size_t  Ny = Ndim[1]/Step;
    size_t  Nz = Ndim[2]/Step;

    for (size_t j=0;j<Nl;j++)
    {
        // Creating data sets
        double * Density   = new double[  Nx*Ny*Nz];
        double * Gammap    = new double[  Nx*Ny*Nz];
        double * Vvec      = new double[3*Nx*Ny*Nz];

        size_t i=0;
        for (size_t m=0;m<Ndim(2);m+=Step)
        for (size_t l=0;l<Ndim(1);l+=Step)
        for (size_t n=0;n<Ndim(0);n+=Step)
        {
            double rho    = 0.0;
            double gamma  = 0.0;
            Vec3_t vel    = OrthoSys::O;

            for (size_t ni=0;ni<Step;ni++)
            for (size_t li=0;li<Step;li++)
            for (size_t mi=0;mi<Step;mi++)
            {
                rho    += (1.0-Gamma[n+ni][l+li][m+mi])*Rho    [j][n+ni][l+li][m+mi];
                //rho    += Rho    [j][n+ni][l+li][m+mi];
                gamma  += Gamma[n+ni][l+li][m+mi];
                vel    += (1.0-Gamma[n+ni][l+li][m+mi])*Vel    [j][n+ni][l+li][m+mi];
                //vel    += Vel    [j][n+ni][l+li][m+mi];
            }
            rho  /= Step*Step*Step;
            gamma/= Step*Step*Step;
            vel  /= Step*Step*Step;
            Density [i]  = (double) rho;
            Gammap  [i]  = (double) gamma;
            Vvec[3*i  ]  = (double) vel(0);
            Vvec[3*i+1]  = (double) vel(1);
            Vvec[3*i+2]  = (double) vel(2);
            i++;
        }
        
        //Writing data to h5 file
        hsize_t dims[1];
        dims[0] = Nx*Ny*Nz;
        String dsname;
        dsname.Printf("Density_%d",j);
        H5LTmake_dataset_double(file_id,dsname.CStr(),1,dims,Density );
        if (j==0)
        {
            dsname.Printf("Gamma");
            H5LTmake_dataset_double(file_id,dsname.CStr(),1,dims,Gammap  );
        }
        dims[0] = 3*Nx*Ny*Nz;
        dsname.Printf("Velocity_%d",j);
        H5LTmake_dataset_double(file_id,dsname.CStr(),1,dims,Vvec    );
        // The grid dimensions are one set per file, not one per layer.  Writing them
        // inside the layer loop makes HDF5 report "name already exists" for every
        // layer beyond the first (Nl>1), which is noise, not a data problem.
        if (j==0)
        {
            dims[0] = 1;
            int N[1];
            N[0] = Nx;
            dsname.Printf("Nx");
            H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,N);
            N[0] = Ny;
            dsname.Printf("Ny");
            H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,N);
            N[0] = Nz;
            dsname.Printf("Nz");
            H5LTmake_dataset_int(file_id,dsname.CStr(),1,dims,N);
        }

        delete [] Density ;
        delete [] Gammap  ;
        delete [] Vvec    ;
    }

    //Closing the file
    H5Fflush(file_id,H5F_SCOPE_GLOBAL);
    H5Fclose(file_id);

	// Writing xmf fil
    std::ostringstream oss;

    //std::cout << "2" << std::endl;

    if (Ndim(2)==1)
    {
        oss << "<?xml version=\"1.0\" ?>\n";
        oss << "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n";
        oss << "<Xdmf Version=\"2.0\">\n";
        oss << " <Domain>\n";
        oss << "   <Grid Name=\"mesh1\" GridType=\"Uniform\">\n";
        oss << "     <Topology TopologyType=\"2DCoRectMesh\" Dimensions=\"" << Ndim(1) << " " << Ndim(0) << "\"/>\n";
        oss << "     <Geometry GeometryType=\"ORIGIN_DXDY\">\n";
        oss << "       <DataItem Format=\"XML\" NumberType=\"Float\" Dimensions=\"2\"> 0.0 0.0\n";
        oss << "       </DataItem>\n";
        oss << "       <DataItem Format=\"XML\" NumberType=\"Float\" Dimensions=\"2\"> 1.0 1.0\n";
        oss << "       </DataItem>\n";
        oss << "     </Geometry>\n";
        for (size_t j=0;j<Nl;j++)
        {
        oss << "     <Attribute Name=\"Density_" << j << "\" AttributeType=\"Scalar\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Ndim(0) << " " << Ndim(1) << " " << Ndim(2) << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Density_" << j << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        oss << "     <Attribute Name=\"Velocity_" << j << "\" AttributeType=\"Vector\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Ndim(0) << " " << Ndim(1) << " " << Ndim(2) << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Velocity_" << j << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        }
        oss << "     <Attribute Name=\"Gamma\" AttributeType=\"Scalar\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Ndim(0) << " " << Ndim(1) << " " << Ndim(2) << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Gamma\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        oss << "   </Grid>\n";
        oss << " </Domain>\n";
        oss << "</Xdmf>\n";
    }
    
    else
    {
        oss << "<?xml version=\"1.0\" ?>\n";
        oss << "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n";
        oss << "<Xdmf Version=\"2.0\">\n";
        oss << " <Domain>\n";
        oss << "   <Grid Name=\"LBM_Mesh\" GridType=\"Uniform\">\n";
        oss << "     <Topology TopologyType=\"3DCoRectMesh\" Dimensions=\"" << Nz << " " << Ny << " " << Nx << "\"/>\n";
        oss << "     <Geometry GeometryType=\"ORIGIN_DXDYDZ\">\n";
        oss << "       <DataItem Format=\"XML\" NumberType=\"Float\" Dimensions=\"3\"> 0.0 0.0 0.0\n";
        oss << "       </DataItem>\n";
        oss << "       <DataItem Format=\"XML\" NumberType=\"Float\" Dimensions=\"3\"> " << Step*dx << " " << Step*dx  << " " << Step*dx  << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Geometry>\n";
        for (size_t j=0;j<Nl;j++)
        {
        oss << "     <Attribute Name=\"Density_" << j << "\" AttributeType=\"Scalar\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Nz << " " << Ny << " " << Nx << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Density_" << j << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        oss << "     <Attribute Name=\"Velocity_" << j << "\" AttributeType=\"Vector\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Nz << " " << Ny << " " << Nx << " 3\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Velocity_" << j << "\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        }
        oss << "     <Attribute Name=\"Gamma\" AttributeType=\"Scalar\" Center=\"Node\">\n";
        oss << "       <DataItem Dimensions=\"" << Nz << " " << Ny << " " << Nx << "\" NumberType=\"Float\" Precision=\"4\" Format=\"HDF\">\n";
        oss << "        " << fn.CStr() <<":/Gamma\n";
        oss << "       </DataItem>\n";
        oss << "     </Attribute>\n";
        oss << "   </Grid>\n";
        oss << " </Domain>\n";
        oss << "</Xdmf>\n";
    }
    fn = FileKey;
    fn.append(".xmf");
    std::ofstream of(fn.CStr(), std::ios::out);
    of << oss.str();
    of.close();

}

inline double Domain::Feq(size_t k, double Rho, Vec3_t & V)
{
    double VdotC = dot(V,C[k]);
    double VdotV = dot(V,V);
    return W[k]*Rho*(1.0 + 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs));
}

inline double Domain::FeqSW(size_t k, double h, Vec3_t & V)
{
    double VdotC = dot(V,C[k])/Cs;
    double VdotV = dot(V,V)/(Cs*Cs);
    if (k==0)
    {
        return h - 5.0/6.0*g*h*h/(Cs*Cs) - 2.0/3.0*h*VdotV;
    }
    else
    {
        return W[k]*h*(1.5*g*h/(Cs*Cs) + 3.0*VdotC + 4.5*VdotC*VdotC - 1.5*VdotV);
    }
}

inline void Domain::Initialize(size_t il, iVec3_t idx, double TheRho, Vec3_t & TheVel)
{
    size_t ix = idx(0);
    size_t iy = idx(1);
    size_t iz = idx(2);

    BForce[il][ix][iy][iz] = OrthoSys::O;

    for (size_t k=0;k<Nneigh;k++)
    {
        F[il][ix][iy][iz][k] = Feq(k,TheRho,TheVel);
    }

    if (!IsSolid[il][ix][iy][iz])
    {
        Vel[il][ix][iy][iz] = TheVel;
        Rho[il][ix][iy][iz] = TheRho;
    }
    else
    {
        Vel[il][ix][iy][iz] = OrthoSys::O;
        Rho[il][ix][iy][iz] = 0.0;
    }
}

inline void Domain::InitializeSW(iVec3_t idx, double TheH, Vec3_t & TheVel)
{
    size_t ix = idx(0);
    size_t iy = idx(1);
    size_t iz = idx(2);

    BForce[0][ix][iy][iz] = OrthoSys::O;

    for (size_t k=0;k<Nneigh;k++)
    {
        F[0][ix][iy][iz][k] = FeqSW(k,TheH,TheVel);
    }

    if (!IsSolid[0][ix][iy][iz])
    {
        Vel[0][ix][iy][iz] = TheVel;
        Rho[0][ix][iy][iz] = TheH;
    }
    else
    {
        Vel[0][ix][iy][iz] = OrthoSys::O;
        Rho[0][ix][iy][iz] = 0.0;
    }
}

inline void Domain::Initialize(iVec3_t idx, double ThePre, double TheH, double ThePhi, Vec3_t & TheVel)
{
    size_t ix = idx(0);
    size_t iy = idx(1);
    size_t iz = idx(2);
    for (size_t il=0;il<3;il++)
    {
        BForce[il][ix][iy][iz] = OrthoSys::O;
    }

    double Hs = Ts*cap[0];
    double Hl = Tl*cap[1];
    double fl = 0.0;
    if      (TheH>=Hs&&TheH<=Hl) fl = (TheH-Hs)/(Hl-Hs);
    else if (TheH>Hl)            fl = 1.0;
    Vel[2][ix][iy][0](0) = fl;
    Vel[2][ix][iy][0](1) = fl;
    Vel[2][ix][iy][0](2) = 0.0;
    double fs   = 1.0-fl;

    double Cp   = ThePhi*(fs*cap[0] + fl*cap[1])+fl*(1.0-ThePhi)*cap[2];
    double Temp = TheH/Cp;
    if      (TheH>=Hs&&TheH<=Hl) Temp = Ts + (TheH-Hs)/(Hl-Hs)*(Tl - Ts);
    else if (TheH>Hl)            Temp = Tl + (TheH-Hl)/Cp;

    double rhof = ThePhi*(fs*rho[0] + fl*rho[1])+fl*(1.0-ThePhi)*rho[2];
    Rho[0][ix][iy][iz] = 0.0;
    double VdotV = dot(TheVel,TheVel);
    for (size_t k=0;k<Nneigh;k++)
    {
        // Pressure
        double VdotC = dot(TheVel,C[k]);
        double sk    = 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs);
        F[0][ix][iy][iz][k] = W[k]*(3.0*ThePre/(Cs*Cs) + rhof*sk);
        if (k==0) F[0][ix][iy][iz][k] += -3.0*ThePre/(Cs*Cs);
        if (k!=0) Rho[0][ix][iy][iz]  += F[0][ix][iy][iz][k];

        //Phase Field
        F[1][ix][iy][iz][k] = W[k]*ThePhi*(1.0 + 3.0*VdotC/Cs);
        Rho[1][ix][iy][iz] += F[1][ix][iy][iz][k];

        //Enthalpy
        F[2][ix][iy][iz][k] = W[k]*Cp*Temp*(1.0 + sk);
        if (k==0) F[2][ix][iy][iz][k] += TheH - Cp*Temp;
        Rho[2][ix][iy][iz] += F[2][ix][iy][iz][k];
    }

    Rho[0][ix][iy][iz] *= Cs*Cs/3.0/(1.0-W[0]);


    Vel[0][ix][iy][iz] = TheVel;
    Vel[1][ix][iy][iz] = ThePhi*TheVel;



}

inline void Domain::Initialize(iVec3_t idx, double ThePre, double ThePhi, Vec3_t & TheVel)
{
    size_t ix = idx(0);
    size_t iy = idx(1);
    size_t iz = idx(2);
    for (size_t il=0;il<2;il++)
    {
        BForce[il][ix][iy][iz] = OrthoSys::O;
    }

    double rhof = ThePhi*rho[0]+(1.0-ThePhi)*rho[1];
    Rho[0][ix][iy][iz] = 0.0;
    double VdotV = dot(TheVel,TheVel);
    for (size_t k=0;k<Nneigh;k++)
    {
        // Pressure
        double VdotC = dot(TheVel,C[k]);
        double sk    = 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs);
        F[0][ix][iy][iz][k] = W[k]*(3.0*ThePre/(Cs*Cs) + rhof*sk);
        if (k==0) F[0][ix][iy][iz][k] += -3.0*ThePre/(Cs*Cs);
        if (k!=0) Rho[0][ix][iy][iz]  += F[0][ix][iy][iz][k];

        //Phase Field
        F[1][ix][iy][iz][k] = W[k]*ThePhi*(1.0 + 3.0*VdotC/Cs);
        Rho[1][ix][iy][iz] += F[1][ix][iy][iz][k];

    }

    Rho[0][ix][iy][iz] *= Cs*Cs/3.0/(1.0-W[0]);


    Vel[0][ix][iy][iz] = TheVel;
    Vel[1][ix][iy][iz] = ThePhi*TheVel;


}

inline void Domain::SolidPhase(Vec3_t const & XC, double RC)
{
    for (size_t m=0; m<Ndim(0); m++)
    for (size_t n=0; n<Ndim(1); n++)
    for (size_t l=0; l<Ndim(2); l++)  
    {
        Vec3_t XX(m*dx,n*dx,l*dx);
        for (size_t il=0;il<Nl;il++)
        {
            if (norm(XX-XC) < RC)    IsSolid [il][m][n][l] = true ;
        }
    }
}

inline void Domain::SolidCube(Vec3_t const & XC, double LC)
{
    for (size_t m=0; m<Ndim(0); m++)
    for (size_t n=0; n<Ndim(1); n++)
    for (size_t l=0; l<Ndim(2); l++)  
    {
        Vec3_t XX(m*dx,n*dx,l*dx);
        for (size_t il=0;il<Nl;il++)
        {
            if ((fabs(XX(0)-XC(0)) < 0.5*LC)&&(fabs(XX(1)-XC(1)) < 0.5*LC)&&(fabs(XX(2)-XC(2)) < 0.5*LC))    IsSolid [il][m][n][l] = true ;
        }
    }
}

inline void Domain::ApplyForcesSC()
{
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    for (size_t n=0;n<NCellPairs;n++)
    {
        iVec3_t idxc,idxn;
        size_t k = CellPairs[n](2);
        idx2Pt(CellPairs[n](0),idxc,Ndim);
        idx2Pt(CellPairs[n](1),idxn,Ndim);

        size_t ixc = idxc(0);
        size_t iyc = idxc(1);
        size_t izc = idxc(2);
        size_t ixn = idxn(0);
        size_t iyn = idxn(1);
        size_t izn = idxn(2);

        double psic = 0.0;
        double psin = 0.0;

        IsSolid[0][ixc][iyc][izc] ? psic = 0.0 : psic = Psi[0]*exp(-Rhoref[0]/Rho[0][ixc][iyc][izc]);
        IsSolid[0][ixn][iyn][izn] ? psin = 0.0 : psin = Psi[0]*exp(-Rhoref[0]/Rho[0][ixn][iyn][izn]);
//
        Vec3_t bforce = -G[0]*W[k]*C[k]*psic*psin;

        BForce[0][ixc][iyc][izc] += bforce;
        BForce[0][ixn][iyn][izn] -= bforce;
        //
        //IsSolid[0][ixc][iyc][izc] ? psic = 0.0 : psic = 0.5*Psi[0]*Psi[0]*exp(-2.0*Rhoref[0]/Rho[0][ixc][iyc][izc]);
        //IsSolid[0][ixn][iyn][izn] ? psin = 0.0 : psin = 0.5*Psi[0]*Psi[0]*exp(-2.0*Rhoref[0]/Rho[0][ixn][iyn][izn]);
//
        //Vec3_t bforcec = -G[0]*W[k]*C[k]*psin;
        //Vec3_t bforcen = -G[0]*W[k]*C[k]*psic;
//
        //BForce[0][ixc][iyc][izc] += bforcec;
        //BForce[0][ixn][iyn][izn] -= bforcen;
    }
}

inline void Domain::ApplyForcesSCSS()
{
    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t n=0;n<NCellPairs;n++)
    {
        iVec3_t idxc,idxn;
        size_t k = CellPairs[n](2);
        idx2Pt(CellPairs[n](0),idxc,Ndim);
        idx2Pt(CellPairs[n](1),idxn,Ndim);

        size_t ixc = idxc(0);
        size_t iyc = idxc(1);
        size_t izc = idxc(2);
        size_t ixn = idxn(0);
        size_t iyn = idxn(1);
        size_t izn = idxn(2);

        double psic  = 0.0;
        double psin  = 0.0;
        bool   solid = false;

        IsSolid[0][ixc][iyc][izc] ? psic = 1.0, solid = true : psic = Rho[0][ixc][iyc][izc];
        IsSolid[0][ixn][iyn][izn] ? psin = 1.0, solid = true : psin = Rho[0][ixn][iyn][izn];

        Vec3_t bforce = OrthoSys::O;
        if (solid) bforce = -Gs[0]*W[k]*C[k]*psic*psin;

        BForce[0][ixc][iyc][izc] += bforce;
        BForce[0][ixn][iyn][izn] -= bforce;
    }
}

inline void Domain::ApplyForcesMP()
{
    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t n=0;n<NCellPairs;n++)
    {
        iVec3_t idxc,idxn;
        size_t k = CellPairs[n](2);
        idx2Pt(CellPairs[n](0),idxc,Ndim);
        idx2Pt(CellPairs[n](1),idxn,Ndim);

        size_t ixc = idxc(0);
        size_t iyc = idxc(1);
        size_t izc = idxc(2);
        size_t ixn = idxn(0);
        size_t iyn = idxn(1);
        size_t izn = idxn(2);

        double psic = 0.0;
        double psin = 0.0;

        double Gt   = Gmix;

        IsSolid[0][ixc][iyc][izc] ? psic = 1.0, Gt = Gs[1] : psic = Rho[0][ixc][iyc][izc];
        IsSolid[1][ixn][iyn][izn] ? psin = 1.0, Gt = Gs[0] : psin = Rho[1][ixn][iyn][izn];

        Vec3_t bforce = -Gt*W[k]*C[k]*psic*psin;

        BForce[0][ixc][iyc][izc] += bforce;
        BForce[1][ixn][iyn][izn] -= bforce;

        Gt          = Gmix;

        IsSolid[1][ixc][iyc][izc] ? psic = 1.0, Gt = Gs[0] : psic = Rho[1][ixc][iyc][izc];
        IsSolid[0][ixn][iyn][izn] ? psin = 1.0, Gt = Gs[1] : psin = Rho[0][ixn][iyn][izn];

        bforce      = -Gt*W[k]*C[k]*psic*psin;

        BForce[1][ixc][iyc][izc] += bforce;
        BForce[0][ixn][iyn][izn] -= bforce;
    }
}

inline void Domain::ApplyForcesSCMP()
{
    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t n=0;n<NCellPairs;n++)
    {
        iVec3_t idxc,idxn;
        size_t k = CellPairs[n](2);
        idx2Pt(CellPairs[n](0),idxc,Ndim);
        idx2Pt(CellPairs[n](1),idxn,Ndim);

        size_t ixc = idxc(0);
        size_t iyc = idxc(1);
        size_t izc = idxc(2);
        size_t ixn = idxn(0);
        size_t iyn = idxn(1);
        size_t izn = idxn(2);

        double psic = 0.0;
        double psin = 0.0;

        IsSolid[0][ixc][iyc][izc] ? psic = 0.0 : psic = Psi[0]*exp(-Rhoref[0]/Rho[0][ixc][iyc][izc]);
        IsSolid[0][ixn][iyn][izn] ? psin = 0.0 : psin = Psi[0]*exp(-Rhoref[0]/Rho[0][ixn][iyn][izn]);

        Vec3_t bforce = -G[0]*W[k]*C[k]*psic*psin;

        BForce[0][ixc][iyc][izc] += bforce;
        BForce[0][ixn][iyn][izn] -= bforce;

        IsSolid[1][ixc][iyc][izc] ? psic = 0.0 : psic = Psi[1]*exp(-Rhoref[1]/Rho[1][ixc][iyc][izc]);
        IsSolid[1][ixn][iyn][izn] ? psin = 0.0 : psin = Psi[1]*exp(-Rhoref[1]/Rho[1][ixn][iyn][izn]);

        bforce        = -G[1]*W[k]*C[k]*psic*psin;

        BForce[1][ixc][iyc][izc] += bforce;
        BForce[1][ixn][iyn][izn] -= bforce;

        double Gt   = Gmix;

        IsSolid[0][ixc][iyc][izc] ? psic = 1.0, Gt = Gs[1] : psic = Rho[0][ixc][iyc][izc];
        IsSolid[1][ixn][iyn][izn] ? psin = 1.0, Gt = Gs[0] : psin = Rho[1][ixn][iyn][izn];

        bforce      = -Gt*W[k]*C[k]*psic*psin;

        BForce[0][ixc][iyc][izc] += bforce;
        BForce[1][ixn][iyn][izn] -= bforce;

        Gt          = Gmix;

        IsSolid[1][ixc][iyc][izc] ? psic = 1.0, Gt = Gs[0] : psic = Rho[1][ixc][iyc][izc];
        IsSolid[0][ixn][iyn][izn] ? psin = 1.0, Gt = Gs[1] : psin = Rho[0][ixn][iyn][izn];

        bforce      = -Gt*W[k]*C[k]*psic*psin;

        BForce[1][ixc][iyc][izc] += bforce;
        BForce[0][ixn][iyn][izn] -= bforce;
    }
}

inline void Domain::CollideSC()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #ifdef IGNORESOLID
    for (size_t nv=0;nv<ValidNodes.Size();nv++)
    #else
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    #endif
    {
        #ifdef IGNORESOLID
        iVec3_t idx;
        idx2Pt(ValidNodes[nv],idx,Ndim);
        size_t ix = idx(0);
        size_t iy = idx(1);
        size_t iz = idx(2);
        #endif
        if (!IsSolid[0][ix][iy][iz])
        {
            double NonEq[Nneigh];
            double Q = 0.0;
            double tau = Tau[0];
            double rho = Rho[0][ix][iy][iz];
            Vec3_t vel = Vel[0][ix][iy][iz]+dt*tau*BForce[0][ix][iy][iz]/rho;
            double VdotV = dot(vel,vel);
            for (size_t k=0;k<Nneigh;k++)
            {
                double VdotC = dot(vel,C[k]);
                double Feq   = W[k]*rho*(1.0 + 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs));
                NonEq[k] = F[0][ix][iy][iz][k] - Feq;
                Q +=  NonEq[k]*NonEq[k]*EEk[k];
            }
            Q = sqrt(2.0*Q);
            tau = 0.5*(tau+sqrt(tau*tau + 6.0*Q*Sc/rho));

            bool valid = true;
            double alpha = 1.0;
            while (valid)
            {
                valid = false;
                for (size_t k=0;k<Nneigh;k++)
                {
                    Ftemp[0][ix][iy][iz][k] = F[0][ix][iy][iz][k] - alpha*NonEq[k]/tau;
                    if (Ftemp[0][ix][iy][iz][k]<-1.0e-12)
                    {
                        //std::cout << Ftemp[0][ix][iy][iz][k] << std::endl;
                        double temp =  tau*F[0][ix][iy][iz][k]/NonEq[k];
                        if (temp<alpha) alpha = temp;
                        valid = true;
                    }
                    if (std::isnan(Ftemp[0][ix][iy][iz][k]))
                    {
                        std::cout << "CollideSC: Nan found, resetting" << std::endl;
                        std::cout << " " << alpha << " " << iVec3_t(ix,iy,iz) << " " << k << " " << std::endl;
                        throw new Fatal("Domain::CollideSC: Distribution funcitons gave nan value, check parameters");
                    }
                }
            }
        }
        else
        {
            for (size_t k=0;k<Nneigh;k++)
            {
                Ftemp[0][ix][iy][iz][k] = F[0][ix][iy][iz][Op[k]];
            }
        }
    }

    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;
}

inline void Domain::CollideSCDEM()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        if (!IsSolid[0][ix][iy][iz])
        {
            double NonEq[Nneigh];
            double Q = 0.0;
            double tau = Tau[0];
            double gamma = Gamma[ix][iy][iz];
            double Bn = (gamma*(tau-0.5))/((1.0-gamma)+(tau-0.5));
            //double Bn = gamma;
            double rho = Rho[0][ix][iy][iz];
            Vec3_t vel = Vel[0][ix][iy][iz]+dt*tau*BForce[0][ix][iy][iz]/rho;
            double VdotV = dot(vel,vel);
            for (size_t k=0;k<Nneigh;k++)
            {
                double VdotC = dot(vel,C[k]);
                double Feq   = W[k]*rho*(1.0 + 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs));
                NonEq[k] = F[0][ix][iy][iz][k] - Feq;
                Q +=  NonEq[k]*NonEq[k]*EEk[k];
            }
            Q = sqrt(2.0*Q);
            tau = 0.5*(tau+sqrt(tau*tau + 6.0*Q*Sc/rho));

            bool valid = true;
            double alpha = 1.0;
            while (valid)
            {
                valid = false;
                for (size_t k=0;k<Nneigh;k++)
                {
                    double Ome = Omeis[ix][iy][iz][k];
                    double noneq = (1.0 - Bn)*NonEq[k]/tau-Bn*Ome;
                    Ftemp[0][ix][iy][iz][k] = F[0][ix][iy][iz][k] - alpha*(noneq);
                    if (Ftemp[0][ix][iy][iz][k]<-1.0e-12)
                    {
                        //std::cout << Ftemp[0][ix][iy][iz][k] << std::endl;
                        double temp =  F[0][ix][iy][iz][k]/noneq;
                        if (temp<alpha) alpha = temp;
                        valid = true;
                    }
                    if (std::isnan(Ftemp[0][ix][iy][iz][k]))
                    {
                        std::cout << "CollideSCDEM: Nan found, resetting" << std::endl;
                        std::cout << " " << alpha << " " << iVec3_t(ix,iy,iz) << " " << k << " " << Ome << " " << Bn << " " << NonEq[k] << " " << tau << " " << F[0][ix][iy][iz][k] << " " << Rho[0][ix][iy][iz] <<  std::endl;
                        throw new Fatal("Domain::CollideMPM: Distribution functions gave nan value, check parameters");
                    }
                }
            }
        }
        else
        {
            for (size_t k=0;k<Nneigh;k++)
            {
                Ftemp[0][ix][iy][iz][k] = F[0][ix][iy][iz][Op[k]];
            }
        }
    }

    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;
}

inline void Domain::CollideMPM()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        if (!IsSolid[0][ix][iy][iz])
        {
            double NonEq[Nneigh];
            double Q = 0.0;
            double tau = Tau[0];
            //double gamma = Gamma[ix][iy][iz];
            //double Bn = (gamma*(tau-0.5))/((1.0-gamma)+(tau-0.5));
            double rho = Rho[0][ix][iy][iz];
            Vec3_t vel = Vel[0][ix][iy][iz]+dt*tau*BForce[0][ix][iy][iz]/rho;
            double VdotV = dot(vel,vel);
            for (size_t k=0;k<Nneigh;k++)
            {
                double VdotC = dot(vel,C[k]);
                double Feq   = W[k]*rho*(1.0 + 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs));
                NonEq[k] = F[0][ix][iy][iz][k] - Feq;
                Q +=  NonEq[k]*NonEq[k]*EEk[k];
            }
            Q = sqrt(2.0*Q);
            tau = 0.5*(tau+sqrt(tau*tau + 6.0*Q*Sc/rho));
            
            bool valid = true;
            double alpha = 1.0;
            double alphat= 1.0;
            //double Bn = gamma;
            //double Bn = 0.0;
            size_t ntry = 0;
            while (valid)
            {
                ntry++;
                valid = false;
                alpha = alphat;
                for (size_t k=0;k<Nneigh;k++)
                {
                    //double Ome = Omeis[ix][iy][iz][k];
                    //if (gamma>1.5)
                    //{ 
                        //Bn = 0.0;
                    //}
                    //double noneq = (1.0 - Bn)*NonEq[k]/tau-Ome;
                    //double noneq = (1.0 - Bn)*NonEq[k]/tau;
                    double noneq = NonEq[k]/tau;
                    Ftemp[0][ix][iy][iz][k] = F[0][ix][iy][iz][k] - alpha*(noneq);
                    if (Ftemp[0][ix][iy][iz][k]<-1.0e-6)
                    {
                        //std::cout << Ftemp[0][ix][iy][iz][k] << std::endl;
                        double temp =  F[0][ix][iy][iz][k]/noneq;
                        if (temp<alphat) alphat = temp;
                        valid = true;
                        if (ntry>3)
                        {
                            std::cout << "Too many tries to fix distribution function" << std::endl;
                            std::cout << "idx " << iVec3_t(ix,iy,iz) << std::endl;
                            std::cout << "k   " << k                 << C[k] << std::endl;
                            std::cout << "F+k " << Ftemp[0][ix][iy][iz][k] << std::endl;
                            std::cout << "Fk "  << F    [0][ix][iy][iz][k] << std::endl;
                            //std::cout << "Ome "  << Ome                     << std::endl;
                            std::cout << "Rho "  << Rho[0][ix][iy][iz]      << std::endl;
                            std::cout << "Vel "  << Vel[0][ix][iy][iz]      << std::endl;
                            std::cout << "Gamma "  << Gamma[ix][iy][iz]      << std::endl;
                            std::cout << "Time "   << Time      << std::endl;
                            throw new Fatal("Domain::CollideMPM: Distribution functions gave negative value");
                        }
                    }
                    if (std::isnan(Ftemp[0][ix][iy][iz][k]))
                    {
                        std::cout << "CollideMPM: Nan found, resetting" << std::endl;
                        //std::cout << " " << alpha << " " << iVec3_t(ix,iy,iz) << " " << k << " " << " " << Ome << std::endl;
                        std::cout << " " << alpha << " " << iVec3_t(ix,iy,iz) << " " << k << " " << std::endl;
                        throw new Fatal("Domain::CollideMPM: Distribution funcitons gave nan value, check parameters");
                    }
                }
            }
        }
        else
        {
            for (size_t k=0;k<Nneigh;k++)
            {
                Ftemp[0][ix][iy][iz][k] = F[0][ix][iy][iz][Op[k]];
            }
        }
    }

    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;
}

inline void Domain::CollideMP ()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        Vec3_t Vmix = OrthoSys::O;
        double den  = 0.0;
        for (size_t il=0;il<Nl;il++)
        {
            Vmix += Rho[il][ix][iy][iz]*Vel[il][ix][iy][iz]/Tau[il];
            den  += Rho[il][ix][iy][iz]/Tau[il];
        }
        Vmix /= den;

        for (size_t il=0;il<Nl;il++)
        {
            if (!IsSolid[il][ix][iy][iz])
            {
                double rho = Rho[il][ix][iy][iz];
                Vec3_t vel = Vmix + dt*Tau[il]*BForce[il][ix][iy][iz]/rho;
                //Vec3_t vel = Vel[il][ix][iy][iz] + dt*Tau[il]*BForce[il][ix][iy][iz]/rho;
                double VdotV = dot(vel,vel);
                bool valid = true;
                double alpha = 1.0;
                while (valid)
                {
                    valid = false;
                    for (size_t k=0;k<Nneigh;k++)
                    {
                        double VdotC = dot(vel,C[k]);
                        double Feq   = W[k]*rho*(1.0 + 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs));
                        Ftemp[il][ix][iy][iz][k] = F[il][ix][iy][iz][k] - alpha*(F[il][ix][iy][iz][k] - Feq)/Tau[il];
                        if (Ftemp[il][ix][iy][iz][k]<-1.0e-12)
                        {
                            //std::cout << Ftemp[il][ix][iy][iz][k] << std::endl;
                            double temp =  Tau[il]*F[il][ix][iy][iz][k]/(F[il][ix][iy][iz][k] - Feq);
                            if (temp<alpha) alpha = temp;
                            valid = true;
                        }
                        if (std::isnan(Ftemp[il][ix][iy][iz][k]))
                        {
                            std::cout << "CollideMP: Nan found, resetting" << std::endl;
                            std::cout << " " << alpha << " " << iVec3_t(ix,iy,iz) << " " << k << " " << std::endl;
                            throw new Fatal("Domain::CollideMP: Distribution funcitons gave nan value, check parameters");
                        }
                    }
                }
            }
            else
            {
                for (size_t k=0;k<Nneigh;k++)
                {
                    Ftemp[il][ix][iy][iz][k] = F[il][ix][iy][iz][Op[k]];
                }
            }
        }
    }

    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;
}

inline void Domain::CollideMP_MRTD2Q9 ()
{
    // Multiple-relaxation-time collision of the multicomponent model.  The per
    // cell arithmetic is FLBM::MRTCollideD2Q9 (lib/flbm/lbm.cuh), shared with
    // the CUDA kernel cudaCollideMP_MRTD2Q9 so that both backends evaluate
    // exactly the same expressions; this function only supplies the data layout
    // and, if the case installed one, the extra moment space source.
    //
    // The equilibrium velocity is the mass weighted average of the layers at the
    // cell, (sum_il rho_il u_il)/(sum_il rho_il), and the streaming pass stores
    // Vel with the lattice speed factored in (Vel = Cs u), hence the division.
    //
    // The model fills MRTFrc/MRTSrc from its own force (or step) pass, which
    // Solve runs immediately before this collide, so the moments describe the
    // state the collide is about to read.  This collide knows no equation of
    // state and no model coefficient.
    if (Nneigh!=9) throw new Fatal("Domain::CollideMP_MRTD2Q9: the MRT moment matrix is D2Q9 only (Nneigh = %zd)",Nneigh);
    if (Nl>3)      throw new Fatal("Domain::CollideMP_MRTD2Q9: at most 3 layers are supported (Nl = %zd)",Nl);
    //The source moments are data, not a pass: the model fills MRTFrc/MRTSrc
    //in its force (or step) pass, which Solve always runs before this collide.

    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);
    size_t Nc = nx*ny*nz;

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        size_t const ic = ix+iy*nx+iz*nx*ny;

        // Shared velocity of this cell: the mass weighted average of the raw
        // second moments, plus dt F/(2 rho) per layer when MRTVelShift is set.
        // That half step is the equilibrium velocity of the reference scheme
        // (its Eq. 11, `Vel = (sum f c + dt F/2) Cs/rho`); together with the
        // (I - S/2) factor of the source it makes the momentum input exactly
        // dt F at s_j = 1.  Without it the source is the only force channel and
        // s_j = 1 halves the force (s_j = 0 applies all of it).
        Vec3_t Vmix = OrthoSys::O;
        Vec3_t Fsum = OrthoSys::O;
        double den  = 0.0;
        for (size_t il=0;il<Nl;il++)
        {
            Vmix += Rho[il][ix][iy][iz]*Vel[il][ix][iy][iz];
            den  += Rho[il][ix][iy][iz];
            if (MRTVelShift) Fsum += BForce[il][ix][iy][iz];
        }
        Vec3_t const ueff = (den>0.0) ? (Vmix+((MRTVelShift)?(0.5*dt*Cs*Fsum):OrthoSys::O))/(Cs*den) : OrthoSys::O;

        for (size_t il=0;il<Nl;il++)
        {
            if (IsSolid[il][ix][iy][iz])
            {
                for (size_t k=0;k<Nneigh;k++) Ftemp[il][ix][iy][iz][k] = F[il][ix][iy][iz][Op[k]];
                continue;
            }

            double const rho = Rho[il][ix][iy][iz];
            double const s_v = 1.0/Tau[il];

            // The caller's extra moment space moments of this cell and layer,
            // moment major (k*Nl*Nc + il*Nc + ic); frc goes inside the
            // (I-S/2) factor, src outside it.
            double frc[9], src[9];
            for (size_t k=0;k<9;k++) frc[k] = (MRTFrc!=NULL) ? MRTFrc[k*Nl*Nc+il*Nc+ic] : 0.0;
            for (size_t k=0;k<9;k++) src[k] = (MRTSrc!=NULL) ? MRTSrc[k*Nl*Nc+il*Nc+ic] : 0.0;

            double f [9];
            double fn[9];
            for (size_t k=0;k<9;k++) f[k] = F[il][ix][iy][iz][k];
            FLBM::MRTCollideD2Q9(f,rho,ueff(0),ueff(1),BForce[il][ix][iy][iz](0),BForce[il][ix][iy][iz](1),
                             dt,s_rho,s_e,s_sai,s_j,s_q,s_v,frc,src,fn,PosLim);
            for (size_t k=0;k<9;k++) Ftemp[il][ix][iy][iz][k] = f[k]-fn[k];
        }
    }

    // The CPU collide functions hand the result over by swapping the two
    // population arrays (Solve does not swap them on this path); the CUDA
    // kernels only fill Ftemp and Solve swaps pF/pFtemp for them.
    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;
}

// Single component (single fluid) MRT collide: the same nine moment operator as
// CollideMP_MRTD2Q9, with that routine's layer loop and mass weighted mixture
// velocity degenerating to one fluid.  It is a separate entry point for the
// same reason CollideSC and CollideMP are separate: the operator a case selects
// is then visible in its source, and a layer count the name does not fit throws
// instead of silently averaging.  For Nl==1 the two produce identical numbers.
inline void Domain::CollideMRTD2Q9 ()
{
    if (Nl!=1) throw new Fatal("Domain::CollideMRTD2Q9: the single component MRT collide needs Nl==1 (Nl = %zd); use CollideMP_MRTD2Q9 for several fluids",Nl);
    CollideMP_MRTD2Q9();
}

#ifdef USE_CUDA
inline void Domain::CollideMRTD2Q9_CU ()
{
    if (Nl!=1) throw new Fatal("Domain::CollideMRTD2Q9_CU: the single component MRT collide needs Nl==1 (Nl = %zd); use CollideMP_MRTD2Q9_CU for several fluids",Nl);
    CollideMP_MRTD2Q9_CU();
}
#endif

// Single component entry point of the D3Q15 MRT, the counterpart of
// CollideMRTD2Q9: the multicomponent collide already handles one layer (it
// loops over Nl), so this is the guard that spells the contract out and gives
// the scheme its own name.  A case with Nl==1 can call either one.
inline void Domain::CollideMRTD3Q15 ()
{
    if (Nl!=1) throw new Fatal("Domain::CollideMRTD3Q15: the single component MRT collide needs Nl==1 (Nl = %zd); use CollideMP_MRTD3Q15 for several fluids",Nl);
    CollideMP_MRTD3Q15();
}

inline void Domain::CollideMP_MRTD3Q15 ()
{
    // Multiple-relaxation-time collision of the multicomponent model on the
    // D3Q15 lattice.  The per cell arithmetic is FLBM::MRTCollideD3Q15
    // (lib/flbm/lbm.cuh), shared with the CUDA kernel cudaCollideMP_MRTD3Q15,
    // so both backends evaluate the same expressions and this function only
    // supplies the layout, the shared velocity and the solid bounce-back.
    //
    // The built-in collide carries no model term at all (the same is true of
    // the D2Q9 one).  A model that wants its own source terms writes them into
    // the 15 moments of MRTFrc/MRTSrc from its force (or step) pass, which Solve
    // runs right before this collide (see CollideMP_MRTD2Q9 for the contract).
    // Note that a source written for the nine-moment set does not carry over:
    // the moment rows of the two lattices are different.
    if (Nneigh!=15) throw new Fatal("Domain::CollideMP_MRTD3Q15: the MRT moment matrix is D3Q15 only (Nneigh = %zd)",Nneigh);
    if (Nl>3)       throw new Fatal("Domain::CollideMP_MRTD3Q15: at most 3 layers are supported (Nl = %zd)",Nl);
    //The source moments are data, not a pass: the model fills MRTFrc/MRTSrc
    //in its force (or step) pass, which Solve always runs before this collide.

    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);
    size_t Nc = nx*ny*nz;

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        size_t const ic = ix+iy*nx+iz*nx*ny;
        // Shared velocity of this cell, as in the D2Q9 collide: the streaming
        // pass stores Vel = Cs u, and MRTVelShift adds the dt F/(2 rho) half
        // step of the reference scheme (see CollideMP_MRTD2Q9).
        Vec3_t Vmix = OrthoSys::O;
        Vec3_t Fsum = OrthoSys::O;
        double den  = 0.0;
        for (size_t il=0;il<Nl;il++)
        {
            Vmix += Rho[il][ix][iy][iz]*Vel[il][ix][iy][iz];
            den  += Rho[il][ix][iy][iz];
            if (MRTVelShift) Fsum += BForce[il][ix][iy][iz];
        }
        Vec3_t const ueff = (den>0.0) ? (Vmix+((MRTVelShift)?(0.5*dt*Cs*Fsum):OrthoSys::O))/(Cs*den) : OrthoSys::O;

        for (size_t il=0;il<Nl;il++)
        {
            if (IsSolid[il][ix][iy][iz])
            {
                for (size_t k=0;k<Nneigh;k++) Ftemp[il][ix][iy][iz][k] = F[il][ix][iy][iz][Op[k]];
                continue;
            }

            double const rho = Rho[il][ix][iy][iz];
            double const s_v = 1.0/Tau[il];

            // The caller's extra moment space moments of this cell and layer,
            // moment major (k*Nl*Nc + il*Nc + ic); frc goes inside the
            // (I-S/2) factor, src outside it.
            double frc[15], src[15];
            for (size_t k=0;k<15;k++) frc[k] = (MRTFrc!=NULL) ? MRTFrc[k*Nl*Nc+il*Nc+ic] : 0.0;
            for (size_t k=0;k<15;k++) src[k] = (MRTSrc!=NULL) ? MRTSrc[k*Nl*Nc+il*Nc+ic] : 0.0;

            double f [15];
            double fn[15];
            for (size_t k=0;k<15;k++) f[k] = F[il][ix][iy][iz][k];
            FLBM::MRTCollideD3Q15(f,rho,ueff(0),ueff(1),ueff(2),
                                  BForce[il][ix][iy][iz](0),BForce[il][ix][iy][iz](1),BForce[il][ix][iy][iz](2),
                                  dt,s_rho,s_e,s_sai,s_j,s_q,s_v,s_pi,frc,src,fn);
            for (size_t k=0;k<15;k++) Ftemp[il][ix][iy][iz][k] = f[k]-fn[k];
        }
    }

    // Same hand-over as every other CPU collide: swap here, Solve does not.
    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;
}

inline void Domain::CollideEFS_SRT()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        if (!IsSolid[0][ix][iy][iz])
        {
            double tau   = Tau[0];
            double rho   = Rho[0][ix][iy][iz];
            Vec3_t vel   = Vel[0][ix][iy][iz];

            for (size_t k=0;k<Nneigh;k++)
            {
                double Feqtmp = Feq(k,rho,vel);
                double Ftmp   = 3.0/rho * Feqtmp*dot(BForce[0][ix][iy][iz],(C[k]-vel))/(Cs*Cs);
                Ftemp[0][ix][iy][iz][k] = 1.0/tau*Feqtmp + (1.0-0.5/tau)*dt*Ftmp + (1.0-1.0/tau)*F[0][ix][iy][iz][k];   
            }
        }

        else
        //if    (IsSolid[0][ix][iy][iz])
        {
            for (size_t k=0;k<Nneigh;k++)
            {
                Ftemp[0][ix][iy][iz][k] = F[0][ix][iy][iz][Op[k]];                                        // bounce-back BC scheme --- 20170228
            }
        }
    }

    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;
}

inline void Domain::StreamSC()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #ifdef IGNORESOLID
    for (size_t nv=0;nv<ValidNodes.Size();nv++)
    #else
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    #endif
    {
        #ifdef IGNORESOLID
        iVec3_t idx;
        idx2Pt(ValidNodes[nv],idx,Ndim);
        size_t ix = idx(0);
        size_t iy = idx(1);
        size_t iz = idx(2);
        #endif
        for (size_t k=0;k<Nneigh;k++)
        {
            size_t nix = (size_t)((int)ix + (int)C[k](0) + (int)Ndim(0))%Ndim(0);
            size_t niy = (size_t)((int)iy + (int)C[k](1) + (int)Ndim(1))%Ndim(1);
            size_t niz = (size_t)((int)iz + (int)C[k](2) + (int)Ndim(2))%Ndim(2);
            Ftemp[0][nix][niy][niz][k] = F[0][ix][iy][iz][k];
        }
    }

    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;

    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #ifdef IGNORESOLID
    for (size_t nv=0;nv<ValidNodes.Size();nv++)
    #else
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    #endif
    {
        #ifdef IGNORESOLID
        iVec3_t idx;
        idx2Pt(ValidNodes[nv],idx,Ndim);
        size_t ix = idx(0);
        size_t iy = idx(1);
        size_t iz = idx(2);
        #endif
        BForce[0][ix][iy][iz] = OrthoSys::O;
        Vel   [0][ix][iy][iz] = OrthoSys::O;
        Rho   [0][ix][iy][iz] = 0.0;
        if (!IsSolid[0][ix][iy][iz])
        {
            for (size_t k=0;k<Nneigh;k++)
            {
                Rho[0][ix][iy][iz] +=  F[0][ix][iy][iz][k];
                Vel[0][ix][iy][iz] +=  F[0][ix][iy][iz][k]*C[k];
            }
            Vel[0][ix][iy][iz] *= Cs/Rho[0][ix][iy][iz];
        }
    }
}

inline void Domain::StreamMPM()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        for (size_t k=0;k<Nneigh;k++)
        {
            size_t nix = (size_t)((int)ix + (int)C[k](0) + (int)Ndim(0))%Ndim(0);
            size_t niy = (size_t)((int)iy + (int)C[k](1) + (int)Ndim(1))%Ndim(1);
            size_t niz = (size_t)((int)iz + (int)C[k](2) + (int)Ndim(2))%Ndim(2);
            //if (fabs(Gamma[ix][iy][iz]-1.0)>0.5&&fabs(Gamma[nix][niy][niz]-1.0)>0.5)
            //if (fabs(Gamma[ix][iy][iz]-1.0)>0.5)
            //{
                Ftemp[0][nix][niy][niz][k] = F[0][ix][iy][iz][k];
            //}
            //else
            //{
                 //Ftemp[0][ix][iy][iz][k] = F[0][ix][iy][iz][k];
            //}
        }
    }

    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;
}

inline void Domain::StreamMP()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    for (size_t il=0;il<Nl;il++)
    {
        #ifdef USE_OMP
        #pragma omp parallel for schedule(static) num_threads(Nproc)
        #endif
        for (size_t ix=0;ix<nx;ix++)
        for (size_t iy=0;iy<ny;iy++)
        for (size_t iz=0;iz<nz;iz++)
        {
            for (size_t k=0;k<Nneigh;k++)
            {
                size_t nix = (size_t)((int)ix + (int)C[k](0) + (int)Ndim(0))%Ndim(0);
                size_t niy = (size_t)((int)iy + (int)C[k](1) + (int)Ndim(1))%Ndim(1);
                size_t niz = (size_t)((int)iz + (int)C[k](2) + (int)Ndim(2))%Ndim(2);
                Ftemp[il][nix][niy][niz][k] = F[il][ix][iy][iz][k];
            }
        }
    }

    double ***** tmp = F;
    F = Ftemp;
    Ftemp = tmp;

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        for (size_t il=0;il<Nl;il++)
        {
            Vel   [il][ix][iy][iz] = OrthoSys::O;
            Rho   [il][ix][iy][iz] = 0.0;
            if (!IsSolid[il][ix][iy][iz])
            {
                for (size_t k=0;k<Nneigh;k++)
                {
                    Rho[il][ix][iy][iz] +=  F[il][ix][iy][iz][k];
                    Vel[il][ix][iy][iz] +=  F[il][ix][iy][iz][k]*C[k];
                }
                Vel[il][ix][iy][iz] *= Cs/Rho[il][ix][iy][iz];
            }
            BForce[il][ix][iy][iz] = OrthoSys::O;
        }
    }
}

inline void Domain::StreamEFS_SRT()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        for (size_t k=0;k<Nneigh;k++)
        {
            size_t nix = (size_t)((int)ix + (int)C[k](0) + (int)Ndim(0))%Ndim(0);
            size_t niy = (size_t)((int)iy + (int)C[k](1) + (int)Ndim(1))%Ndim(1);
            size_t niz = (size_t)((int)iz + (int)C[k](2) + (int)Ndim(2))%Ndim(2);                          // periodic BC scheme 
            Ftemp[0][nix][niy][niz][k] = F[0][ix][iy][iz][k];                                            //
        }
    }

    double ***** tmp = F;
    F  = Ftemp;
    Ftemp = tmp;

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        Vel   [0][ix][iy][iz] = OrthoSys::O;                                                               // in fact the solid nodes are specified zero values. Good.   --- 20170302 
        Rho   [0][ix][iy][iz] = 0.0;
        if (!IsSolid[0][ix][iy][iz])
        {
            for (size_t k=0;k<Nneigh;k++)
            {
                Rho[0][ix][iy][iz] +=  F[0][ix][iy][iz][k];                                               // calculating density
                Vel[0][ix][iy][iz] +=  F[0][ix][iy][iz][k]*C[k];
            }
            Vel[0][ix][iy][iz] += 0.5*dt*BForce[0][ix][iy][iz];  // calculating velocity
            Vel[0][ix][iy][iz] *= Cs/Rho[0][ix][iy][iz];
        }
        BForce[0][ix][iy][iz] = OrthoSys::O; 
    }

}

inline void Domain::VelDen()
{
    size_t nx = Ndim(0);
    size_t ny = Ndim(1);
    size_t nz = Ndim(2);

    #ifdef USE_OMP
    #pragma omp parallel for schedule(static) num_threads(Nproc)
    #endif
    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        //BForce[0][ix][iy][iz] = OrthoSys::O;
        Vel   [0][ix][iy][iz] = OrthoSys::O;
        Rho   [0][ix][iy][iz] = 0.0;
        if (!IsSolid[0][ix][iy][iz])
        {
            for (size_t k=0;k<Nneigh;k++)
            {
                Rho[0][ix][iy][iz] +=  F[0][ix][iy][iz][k];
                Vel[0][ix][iy][iz] +=  F[0][ix][iy][iz][k]*C[k];
            }
            Vel[0][ix][iy][iz] *= Cs/Rho[0][ix][iy][iz];
        }
    }
}

inline void Domain::Save(char const *FileKey)
{
    String fn(FileKey);
    fn.append(".hdf5");
    hid_t file_id;
    file_id = H5Fcreate(fn.CStr(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    size_t Nx = Ndim[0];
    size_t Ny = Ndim[1];
    size_t Nz = Ndim[2];

#ifdef USE_CUDA
    thrust:: host_vector<real>  hF;
    hF = bF;
    for (size_t j = 0; j < Nl     ; j++)
    for (size_t m = 0; m < Ndim(2); m++)
    for (size_t l = 0; l < Ndim(1); l++)
    for (size_t n = 0; n < Ndim(0); n++)
    for (size_t k = 0; k < Nneigh ; k++)
    {
        // bF is direction-major, F[j][n][l][m][k] is cell-contiguous.
        size_t Nn = (j*Nneigh + k)*Ncells + (size_t)n + (size_t)l*Ndim(0) + (size_t)m*Ndim(0)*Ndim(1);
        F[j][n][l][m][k] = hF[Nn];
    }
#endif
    for (size_t j = 0; j < Nl; j++)
    {
        // Creating data sets
        double *f       = new double[Nneigh * Nx * Ny * Nz];
        double *solid   = new double[Nx*Ny*Nz];
        double *bforce  = new double[3*Nx*Ny*Nz];

        size_t i = 0;
        for (size_t m = 0; m < Ndim(2); m++)
        for (size_t l = 0; l < Ndim(1); l++)
        for (size_t n = 0; n < Ndim(0); n++)
        {
            for (size_t k = 0; k < Nneigh; k++)
            {
                f[Nneigh * i + k] = F[j][n][l][m][k];
            }
            solid[i]  = IsSolid[j][n][l][m] ? 1.0 : 0.0;

            bforce[3*i]   = BForce[j][n][l][m](0);
            bforce[3*i+1] = BForce[j][n][l][m](1);
            bforce[3*i+2] = BForce[j][n][l][m](2);
            i++;
        }

        // Writing data to h5 file
        hsize_t dims[1];
        dims[0] = Nneigh * Nx * Ny * Nz;
        String dsname;

        dsname.Printf("F_%d", j);
        H5LTmake_dataset_double(file_id, dsname.CStr(), 1, dims, f);

        dims[0] = Nx*Ny*Nz;
        dsname.Printf("Solid_%d",j);
        H5LTmake_dataset_double(file_id, dsname.CStr(), 1, dims, solid);

        dims[0] = 3*Nx*Ny*Nz;
        dsname.Printf("bforce_%d",j);
        H5LTmake_dataset_double(file_id, dsname.CStr(),1, dims, bforce);

        // One set of grid dimensions per file, written with the first layer only.
        if (j==0)
        {
            dims[0] = 1;
            int N[1];
            N[0] = Nneigh * Nx * Ny * Nz;
            dsname.Printf("Ncell");
            H5LTmake_dataset_int(file_id, dsname.CStr(), 1, dims, N);

            N[0] = Nx;
            dsname.Printf("Nx");
            H5LTmake_dataset_int(file_id, dsname.CStr(), 1, dims, N);

            N[0] = Ny;
            dsname.Printf("Ny");
            H5LTmake_dataset_int(file_id, dsname.CStr(), 1, dims, N);

            N[0] = Nz;
            dsname.Printf("Nz");
            H5LTmake_dataset_int(file_id, dsname.CStr(), 1, dims, N);
        }

        delete[] f;
        delete[] solid;
        delete[] bforce;
    }


    // Closing the file
    H5Fflush(file_id, H5F_SCOPE_GLOBAL);
    H5Fclose(file_id);
}

inline void Domain::Load(char const *FileKey)
{
    // Opening the file for reading
    String fn(FileKey);
    fn.append(".hdf5");
    if (!Util::FileExists(fn))
        throw new Fatal("File <%s> not found", fn.CStr());
    printf("\n%s--- Loading file %s --------------------------------------------%s\n", TERM_CLR1, fn.CStr(), TERM_RST);

    hid_t file_id;
    file_id = H5Fopen(fn.CStr(), H5F_ACC_RDONLY, H5P_DEFAULT);

    int data[1];
    H5LTread_dataset_int(file_id, "Ncell", data);
    int Ncell = data[0];

    H5LTread_dataset_int(file_id, "Nx", data);
    int Nx = data[0];

    H5LTread_dataset_int(file_id, "Ny", data);
    int Ny = data[0];

    H5LTread_dataset_int(file_id, "Nz", data);
    int Nz = data[0];

    for (size_t j = 0; j < (size_t)Nl; j++)
    {

        String dsnameF;
        String dsnamesolid;
        String dsnamebforce;
        dsnameF.Printf("F_%d", j);
        dsnamesolid.Printf("Solid_%d",j);
        dsnamebforce.Printf("bforce_%d",j);

        double *f = new double[Ncell];
        double *solid = new double [Nx*Ny*Nz];
        double *bforce = new double [3*Nx*Ny*Nz];

        H5LTread_dataset_double(file_id, dsnameF.CStr(), f);
        H5LTread_dataset_double(file_id, dsnamesolid.CStr(),solid);
        H5LTread_dataset_double(file_id, dsnamebforce.CStr(),bforce);

        size_t i = 0;
        for (size_t m = 0; m < (size_t)Nz; m++)
        for (size_t l = 0; l < (size_t)Ny; l++)
        for (size_t n = 0; n < (size_t)Nx; n++)
        {
            for (size_t k = 0; k < Nneigh; k++)
            {
                F[j][n][l][m][k] = f[Nneigh * i + k];
                
                //printf("i = %lu, f = %f \n", i, f[Nneigh*i+k]);
            }
            if(solid[i] == 1.0) IsSolid[j][n][l][m] = true;
            
            BForce[j][n][l][m](0) = bforce[3*i];
            BForce[j][n][l][m](1) = bforce[3*i+1];
            BForce[j][n][l][m](2) = bforce[3*i+2];
            i++;
        }

        delete[] f;
        delete[] solid;
        delete[] bforce;
       
    }

    for (size_t j = 0; j < (size_t)Nl; j++)
    {
        for (size_t ix = 0; ix < (size_t)Nx; ix++)
        for (size_t iy = 0; iy < (size_t)Ny; iy++)
        for (size_t iz = 0; iz < (size_t)Nz; iz++)
        {
            Rho[j][ix][iy][iz] = 0.0;
            //BForce[j][ix][iy][iz] = OrthoSys::O;
            Vel[j][ix][iy][iz] = OrthoSys::O;

            if(!IsSolid[j][ix][iy][iz]){

                for (size_t k = 0; k < Nneigh; k++)
                {
                    Rho[j][ix][iy][iz] += F[j][ix][iy][iz][k];
                    Vel[j][ix][iy][iz] += F[j][ix][iy][iz][k] * C[k];
                }
                Vel[j][ix][iy][iz] += 0.5 * dt * BForce[j][ix][iy][iz]; // calculating velocity
                Vel[j][ix][iy][iz] *= Cs / Rho[j][ix][iy][iz];
            }
        }
    }

    H5Fclose(file_id);
    printf("\n%s--- Done --------------------------------------------%s\n", TERM_CLR2, TERM_RST);
}


#ifdef USE_CUDA
inline void Domain::UpLoadDevice(size_t Nc)
{

    lbm_aux lbmaux;

    lbmaux.Nx = Ndim(0);
    lbmaux.Ny = Ndim(1);
    lbmaux.Nz = Ndim(2);
    lbmaux.Ncells    = Ncells;
    lbmaux.Nneigh    = Nneigh;
    lbmaux.NCPairs   = NCellPairs;
    lbmaux.Nl        = Nl;
    lbmaux.Gmix      = Gmix;
    lbmaux.Cs        = Cs;
    lbmaux.Sc        = Sc;
    lbmaux.PosLim    = PosLim;
    lbmaux.dt        = dt;
    lbmaux.dx        = dx;
    lbmaux.iter      = 0;
    lbmaux.Time      = Time;
    lbmaux.g         = g;
    lbmaux.thick     = thick;
    lbmaux.sigma     = sigma;
    lbmaux.Ts        = Ts;
    lbmaux.Tl        = Tl;
    lbmaux.L         = L;

    for (size_t nn=0;nn<Nneigh;nn++)
    {
       lbmaux.C  [nn].x    = C  [nn](0); 
       lbmaux.C  [nn].y    = C  [nn](1); 
       lbmaux.C  [nn].z    = C  [nn](2); 
       lbmaux.EEk[nn]      = EEk[nn]   ; 
       lbmaux.W  [nn]      = W  [nn]   ;
       lbmaux.Op [nn]      = Op [nn]   ;
    }
    
    thrust::host_vector<real>  hF             (Nl*Ncells*Nneigh);
    thrust::host_vector<real>  hFtemp         (Nl*Ncells*Nneigh);
    thrust::host_vector<bool>  hIsSolid       (Nl*Ncells); 
    thrust::host_vector<real3> hBForce        (Nl*Ncells); 
    thrust::host_vector<real3> hVel           (Nl*Ncells); 
    thrust::host_vector<real>  hRho           (Nl*Ncells); 
    thrust::host_vector<uint3> hCellsPairs    (NCellPairs); 



    for (size_t il=0;il<Nl;il++)
    {
        lbmaux.Tau     [il]    = Tau     [il];
        if (Solver==NavierStokes)
        {
            lbmaux.G       [il]    = G       [il];
            lbmaux.Gs      [il]    = Gs      [il];
            lbmaux.Rhoref  [il]    = Rhoref  [il];
            lbmaux.Psi     [il]    = Psi     [il];
        }
        else if (Solver==PhaseField)
        {
            lbmaux.rho     [il]    = rho     [il];
        }
        else if (Solver==PhaseFieldIce)
        {
            lbmaux.rho     [il]    = rho     [il];
            lbmaux.cap     [il]    = cap     [il];
            lbmaux.kap     [il]    = kap     [il];
        }

        for (size_t nz=0;nz<Ndim(2);nz++)
        {
            #pragma omp parallel for schedule(static) num_threads(Nc)
            for (size_t ny=0;ny<Ndim(1);ny++)
            {
                for (size_t nx=0;nx<Ndim(0);nx++)
                {
                    size_t Nm = nx + ny*Ndim(0) + nz*Ndim(1)*Ndim(0) + il*Ncells;
                    hIsSolid[Nm]      = IsSolid  [il][nx][ny][nz];
                    hRho[Nm]          = Rho      [il][nx][ny][nz];
                    hVel[Nm]          = make_real3(Vel[il][nx][ny][nz][0],Vel[il][nx][ny][nz][1],Vel[il][nx][ny][nz][2]);
                    hBForce[Nm]       = make_real3(BForce[il][nx][ny][nz][0],BForce[il][nx][ny][nz][1],BForce[il][nx][ny][nz][2]);
                    //Nm++;
                    for (size_t nn=0;nn<Nneigh;nn++)
                    {
                        // direction-major device layout; the host array and the
                        // on-disk format stay cell-contiguous (see FLBM::FIDX)
                        size_t Nn = (il*Nneigh + nn)*Ncells + (size_t)nx + (size_t)ny*Ndim(0) + (size_t)nz*Ndim(1)*Ndim(0); 
                        hF    [Nn] = F    [il][nx][ny][nz][nn];
                        hFtemp[Nn] = Ftemp[il][nx][ny][nz][nn];
                        //Nn++;
                    }
                }
            }
        }
    }

    for (size_t ic=0;ic<NCellPairs;ic++)
    {
        hCellsPairs[ic] = make_uint3(CellPairs[ic](0),CellPairs[ic](1),CellPairs[ic](2));
    }

    //blbmaux.push_back(lbmaux);

    bF         = hF         ;
    bFtemp     = hFtemp     ;
    bIsSolid   = hIsSolid   ;
    bBForce    = hBForce    ;
    bVel       = hVel       ;
    bRho       = hRho       ;
    bCellPairs = hCellsPairs;


    pF         = thrust::raw_pointer_cast(bF.data());
    pFtemp     = thrust::raw_pointer_cast(bFtemp.data());
    pIsSolid   = thrust::raw_pointer_cast(bIsSolid.data());
    pBForce    = thrust::raw_pointer_cast(bBForce.data());
    pVel       = thrust::raw_pointer_cast(bVel.data());
    pRho       = thrust::raw_pointer_cast(bRho.data());
    pCellPairs = thrust::raw_pointer_cast(bCellPairs.data());
    //plbmaux    = thrust::raw_pointer_cast(blbmaux.data());

    cudaMalloc(&plbmaux, sizeof(lbm_aux));
    cudaMemcpy(plbmaux, &lbmaux, sizeof(lbm_aux), cudaMemcpyHostToDevice);
    

    //cudaCheckUpLoad<<<1,1>>>(plbmaux);

}

inline void Domain::DnLoadDevice(size_t Nc)
{
    thrust::host_vector<real3> hVel;
    thrust::host_vector<real>  hRho;

    hVel = bVel;
    hRho = bRho;

    for (size_t il=0;il<Nl;il++)
    {
        for (size_t nz=0;nz<Ndim(2);nz++)
        {
            #pragma omp parallel for schedule(static) num_threads(Nc)
            for (size_t ny=0;ny<Ndim(1);ny++)
            {
                for (size_t nx=0;nx<Ndim(0);nx++)
                {
                    size_t Nm = nx + ny*Ndim(0) + nz*Ndim(1)*Ndim(0) + il*Ncells;
                    Rho[il][nx][ny][nz]    = hRho[Nm];
                    Vel[il][nx][ny][nz][0] = static_cast<real3>(hVel[Nm]).x;
                    Vel[il][nx][ny][nz][1] = static_cast<real3>(hVel[Nm]).y;
                    Vel[il][nx][ny][nz][2] = static_cast<real3>(hVel[Nm]).z;
                }
            }
        }
    }

    

}
#endif

#ifdef USE_CUDA
// The number of discrete velocities is a run-time property of the lattice, but
// it is fixed for the whole simulation, so the hot kernels are instantiated for
// the usual lattices and selected once per launch.  This lets the compiler fully
// unroll the population loops (no local-memory spill of NonEq[], no dynamic trip
// count) instead of paying for a run-time loop bound on every cell.
inline void LaunchCollideSC (size_t Nneigh, size_t Nblk, size_t Nthread, bool const * IsSolid, real * F, real * Ftemp,
        real3 * BForce, real3 * Vel, real * Rho, FLBM::lbm_aux * lbmaux)
{
    switch (Nneigh)
    {
        case  5: cudaCollideSC< 5><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        case  9: cudaCollideSC< 9><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        case 15: cudaCollideSC<15><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        case 19: cudaCollideSC<19><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        default: cudaCollideSC< 0><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
    }
}

inline void LaunchCollideMP (size_t Nneigh, size_t Nblk, size_t Nthread, bool const * IsSolid, real * F, real * Ftemp,
        real3 * BForce, real3 * Vel, real * Rho, FLBM::lbm_aux * lbmaux)
{
    switch (Nneigh)
    {
        case  5: cudaCollideMP< 5><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        case  9: cudaCollideMP< 9><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        case 15: cudaCollideMP<15><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        case 19: cudaCollideMP<19><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        default: cudaCollideMP< 0><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
    }
}

inline void LaunchCollideMP_MRTD2Q9 (size_t Nneigh, size_t Nblk, size_t Nthread, bool const * IsSolid, real * F, real * Ftemp,
        real3 * BForce, real3 * Vel, real * Rho, real * MRTSrc, real * MRTFrc,
        real s_rho, real s_e, real s_sai, real s_j, real s_q, bool const velshift, FLBM::lbm_aux * lbmaux)
{
    // D2Q9 only: the moment matrix in lib/flbm/lbm.cuh is 9x9.  MRTSrc and
    // MRTFrc may each be NULL, which silences that channel.
    if (Nneigh==9) cudaCollideMP_MRTD2Q9<9><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,MRTSrc,MRTFrc,
                                                          s_rho,s_e,s_sai,s_j,s_q,velshift,lbmaux);
    else throw new Fatal("LaunchCollideMP_MRTD2Q9: the MRT moment matrix is D2Q9 only (Nneigh = %zd)",Nneigh);
}

#ifdef USE_CUDA
inline void Domain::CollideMP_MRTD2Q9_CU ()
{
    // CUDA mirror of CollideMP_MRTD2Q9: the source moments arrive as data
    // (Dom.pMRTFrc/pMRTSrc), filled by the model's force pass, then the kernel.
    if (Nl>3) throw new Fatal("Domain::CollideMP_MRTD2Q9_CU: at most 3 layers are supported (Nl = %zd)",Nl);
    LaunchCollideMP_MRTD2Q9(Nneigh,Ncells/Nthread+1,Nthread,pIsSolid,pF,pFtemp,pBForce,pVel,pRho,pMRTSrc,pMRTFrc,
                        (real)s_rho,(real)s_e,(real)s_sai,(real)s_j,(real)s_q,MRTVelShift,plbmaux);
}
#endif

inline void LaunchCollideMP_MRTD3Q15 (size_t Nneigh, size_t Nblk, size_t Nthread, bool const * IsSolid, real * F, real * Ftemp,
        real3 * BForce, real3 * Vel, real * Rho, real * MRTSrc, real * MRTFrc,
        real s_rho, real s_e, real s_sai, real s_j, real s_q, real s_pi, bool const velshift, FLBM::lbm_aux * lbmaux)
{
    // D3Q15 only: the moment matrix in lib/flbm/lbm.cuh is 15x15.  MRTSrc and
    // MRTFrc may each be NULL, which silences that channel.
    if (Nneigh==15) cudaCollideMP_MRTD3Q15<15><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,MRTSrc,MRTFrc,
                                                            s_rho,s_e,s_sai,s_j,s_q,s_pi,velshift,lbmaux);
    else throw new Fatal("LaunchCollideMP_MRTD3Q15: the MRT moment matrix is D3Q15 only (Nneigh = %zd)",Nneigh);
}

#ifdef USE_CUDA
inline void Domain::CollideMRTD3Q15_CU ()
{
    if (Nl!=1) throw new Fatal("Domain::CollideMRTD3Q15_CU: the single component MRT collide needs Nl==1 (Nl = %zd); use CollideMP_MRTD3Q15_CU for several fluids",Nl);
    CollideMP_MRTD3Q15_CU();
}

inline void Domain::CollideMP_MRTD3Q15_CU ()
{
    // CUDA mirror of CollideMP_MRTD3Q15: the source moments arrive as data
    // (Dom.pMRTFrc/pMRTSrc), filled by the model's force pass, then the kernel.
    if (Nl>3) throw new Fatal("Domain::CollideMP_MRTD3Q15_CU: at most 3 layers are supported (Nl = %zd)",Nl);
    LaunchCollideMP_MRTD3Q15(Nneigh,Ncells/Nthread+1,Nthread,pIsSolid,pF,pFtemp,pBForce,pVel,pRho,pMRTSrc,pMRTFrc,
                             (real)s_rho,(real)s_e,(real)s_sai,(real)s_j,(real)s_q,(real)s_pi,MRTVelShift,plbmaux);
}
#endif


inline void LaunchCollideAD (size_t Nneigh, size_t Nblk, size_t Nthread, bool const * IsSolid, real * F, real * Ftemp,
        real3 * BForce, real3 * Vel, real * Rho, FLBM::lbm_aux * lbmaux)
{
    switch (Nneigh)
    {
        case  5: cudaCollideAD< 5><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        case  9: cudaCollideAD< 9><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        case 15: cudaCollideAD<15><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        case 19: cudaCollideAD<19><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
        default: cudaCollideAD< 0><<<Nblk,Nthread>>>(IsSolid,F,Ftemp,BForce,Vel,Rho,lbmaux); break;
    }
}

inline void LaunchFusedStreamMacro (size_t Nneigh, size_t Nblk, size_t Nthread, bool const * IsSolid, real const * Fpost,
        real * F, real3 * BForce, real3 * Vel, real * Rho, FLBM::lbm_aux * lbmaux)
{
    switch (Nneigh)
    {
        case  5: cudaFusedStreamMacro< 5><<<Nblk,Nthread>>>(IsSolid,Fpost,F,BForce,Vel,Rho,lbmaux); break;
        case  9: cudaFusedStreamMacro< 9><<<Nblk,Nthread>>>(IsSolid,Fpost,F,BForce,Vel,Rho,lbmaux); break;
        case 15: cudaFusedStreamMacro<15><<<Nblk,Nthread>>>(IsSolid,Fpost,F,BForce,Vel,Rho,lbmaux); break;
        case 19: cudaFusedStreamMacro<19><<<Nblk,Nthread>>>(IsSolid,Fpost,F,BForce,Vel,Rho,lbmaux); break;
        default: cudaFusedStreamMacro< 0><<<Nblk,Nthread>>>(IsSolid,Fpost,F,BForce,Vel,Rho,lbmaux); break;
    }
}
#endif

inline void Domain::Solve(double Tf, double dtOut, ptDFun_t ptSetup, ptDFun_t ptReport,
                          char const * TheFileKey, bool RenderVideo, size_t TheNproc)
{
    idx_out     = 0;
    FileKey.Printf("%s",TheFileKey);
    Nproc = TheNproc;

    Util::Stopwatch stopwatch;
    printf("\n%s--- Solving ---------------------------------------------------------------------%s\n",TERM_CLR1    , TERM_RST);
    printf("%s  Number of cores                  =  %zd%s\n"      ,TERM_CLR2, Nproc                                 , TERM_RST);
    printf("%s  Time step                        =  %g%s\n"       ,TERM_CLR2, dt                                    , TERM_RST);
    printf("%s  Grid size                        =  %g%s\n"       ,TERM_CLR2, dx                                    , TERM_RST);
    printf("%s  C parameter                      =  %g%s\n"       ,TERM_CLR2, dx/dt                                 , TERM_RST);
    printf("%s  Number of LBM cells              =  %zd%s\n"      ,TERM_CLR2, Ncells                                , TERM_RST);
    for (size_t i=0;i<Nl;i++)
    {
    printf("%s  Tau of Lattice %zd                 =  %g%s\n"       ,TERM_CLR2, i, Tau[i]                             , TERM_RST);
    }
    printf("%s  Simulated Time                   =  %g%s\n"       ,TERM_CLR2, Tf                                    , TERM_RST);
    //A bad CollideMethod is a setup error: fail here instead of inside the
    //first collide call, which would otherwise throw once per step.
    if (CollideMethod==MRTD2Q9 &&(Nneigh!= 9||Nl>3))
        throw new Fatal("Domain::Solve: CollideMethod = MRTD2Q9 needs the D2Q9 scheme and at most 3 layers (Nneigh = %zd, Nl = %zd)",Nneigh,Nl);
    if (CollideMethod==MRTD3Q15&&(Nneigh!=15||Nl>3))
        throw new Fatal("Domain::Solve: CollideMethod = MRTD3Q15 needs the D3Q15 scheme and at most 3 layers (Nneigh = %zd, Nl = %zd)",Nneigh,Nl);
    #ifdef USE_CUDA
    cudaDeviceProp prop;
    cudaGetDeviceProperties (&prop,0);
    std::cout 
        << TERM_CLR2 
        << "  Using GPU:                       =  " << prop.name << TERM_RST << std::endl;
    #endif


    if (Solver==NavierStokes)
    {
        Array<iVec3_t> CPP(0);

        size_t nx = Ndim(0);
        size_t ny = Ndim(1);
        size_t nz = Ndim(2);

        for (size_t iz=0;iz<nz;iz++)
        for (size_t iy=0;iy<ny;iy++)
        for (size_t ix=0;ix<nx;ix++)
        {
            size_t nc = Pt2idx(iVec3_t(ix,iy,iz),Ndim);
            #ifdef IGNORESOLID
            if (!IsSolid[0][ix][iy][iz]) ValidNodes.Push(nc);
            bool maybevalid = false;
            #endif
            for (size_t k=1;k<Nneigh;k++)
            {
                size_t nix = (size_t)((int)ix + (int)C[k](0) + (int)Ndim(0))%Ndim(0);
                size_t niy = (size_t)((int)iy + (int)C[k](1) + (int)Ndim(1))%Ndim(1);
                size_t niz = (size_t)((int)iz + (int)C[k](2) + (int)Ndim(2))%Ndim(2);
                size_t nb  = Pt2idx(iVec3_t(nix,niy,niz),Ndim);
                #ifdef IGNORESOLID
                if (!IsSolid[0][nix][niy][niz]) maybevalid = true;
                #endif
                if ((fabs(G[0])>1.0e-12||(fabs(Gs[0])>1.0e-12)||(Nl>1))&&(nb>nc))
                {
                    CPP.Push(iVec3_t(nc,nb,k));
                }
            }
            #ifdef IGNORESOLID
            if (IsSolid[0][ix][iy][iz]&&maybevalid) ValidNodes.Push(nc);
            #endif
        }

        NCellPairs = CPP.Size();
        CellPairs = new iVec3_t [NCellPairs];
        for (size_t n=0;n<NCellPairs;n++)
        {
            CellPairs[n] = CPP[n];
        }
    }

    #ifdef IGNORESOLID
    std::cout 
        << TERM_CLR2 
        << "  Number of valid nodes            =  " << ValidNodes.Size() << TERM_RST << std::endl;
    #endif

    #ifdef USE_CUDA
    UpLoadDevice();
    #endif
    
#ifdef USE_CUDA
    size_t cuda_iter = 0;
#endif
    double tout = Time;
    while (Time < Tf)
    {
        if (ptSetup!=NULL) (*ptSetup) ((*this), UserData);
        if (Time >= tout)
        {
            //std::cout << "3" << std::endl;
            #ifdef USE_CUDA
            DnLoadDevice();
            #endif
            //std::cout << "4" << std::endl;
            if (TheFileKey!=NULL)
            {
                String fn;
                fn.Printf    ("%s_%04d", TheFileKey, idx_out);
                if ( RenderVideo) 
                {
                    WriteXDMF(fn.CStr());
                }
                if (ptReport!=NULL) (*ptReport) ((*this), UserData);
            }
            tout += dtOut;
            idx_out++;
        }
        #ifdef USE_CUDA
        if (Solver==NavierStokes && pStepCU!=NULL)
        {
            //User step.  It replaces the force, collide, swaps and stream below
            //and owns every swap; it must leave the post-step populations in
            //Dom.pF.
            (*pStepCU)((*this),UserData);
        }
        else
        {
            if (Solver==NavierStokes)
            {
                // Force pass.  It runs before the collision because the collision
                // reads BForce, and the streaming pass at the end of the previous
                // step has already zeroed it.
                //
                // A user-supplied pForceCU replaces the built-in Shan-Chen launch
                // for every layer count: it is called with the domain and its
                // context, accumulates into the device BForce through dom.pBForce
                // and launches whatever kernels it needs with dom.Nthread.  It is
                // responsible for its own device state.
                if (pForceCU!=NULL)
                {
                    (*pForceCU)((*this),UserData);
                }
                else if (Nl==1)
                {
                    if (fabs(G[0]) >0.0)
                    {
                        cudaApplyForcesSC<<<NCellPairs/Nthread+1,Nthread>>>(pCellPairs,pIsSolid,pBForce,pRho,plbmaux);
                        //cudaDeviceSynchronize();
                    }
                }
                else if ((fabs(G[0])>1.0e-12)||(fabs(G[1])>1.0e-12)||(fabs(Gmix)>1.0e-12))
                {
                    cudaApplyForcesSCMP<<<NCellPairs/Nthread+1,Nthread>>>(pCellPairs,pIsSolid,pBForce,pRho,plbmaux);
                    //cudaDeviceSynchronize();
                }
                // Collide pass.  A user-supplied pCollideCU replaces the built-in
                // launch for every layer count; it writes Ftemp from F, so Solve
                // still owns the swap and the streaming pass that follow.  Without
                // a callback, CollideMethod picks the operator: SRT (the default)
                // is the built-in BGK launch, and MRTD2Q9/MRTD3Q15 the mirrors
                // CollideMP_MRTD2Q9_CU and CollideMP_MRTD3Q15_CU (the single
                // component entry point is selected at Nl==1).
                if      (pCollideCU!=NULL)       (*pCollideCU)((*this),UserData);
                else if (CollideMethod==MRTD2Q9)
                {
                    if (Nl==1) CollideMRTD2Q9_CU();
                    else       CollideMP_MRTD2Q9_CU();
                }
                else if (CollideMethod==MRTD3Q15)
                {
                    if (Nl==1) CollideMRTD3Q15_CU();
                    else       CollideMP_MRTD3Q15_CU();
                }
                else if (Nl==1)                  LaunchCollideSC(Nneigh,Nl*Ncells/Nthread+1,Nthread,pIsSolid,pF,pFtemp,pBForce,pVel,pRho,plbmaux);
                else                             LaunchCollideMP(Nneigh,Ncells/Nthread+1,Nthread,pIsSolid,pF,pFtemp,pBForce,pVel,pRho,plbmaux);
                //cudaDeviceSynchronize();
            }
            else if (Solver==AdvectionDiffusion)
            {
                LaunchCollideAD(Nneigh,Ncells/Nthread+1,Nthread,pIsSolid,pF,pFtemp,pBForce,pVel,pRho,plbmaux);
            }
            else if (Solver==PhaseFieldIce)
            {
                cudaCollidePFI<<<Ncells/Nthread+1,Nthread>>>(pIsSolid,pF,pFtemp,pBForce,pVel,pRho,plbmaux);
            }
            else if (Solver==PhaseField)
            {
                cudaCollidePF<<<Ncells/Nthread+1,Nthread>>>(pIsSolid,pF,pFtemp,pBForce,pVel,pRho,plbmaux);
            }
            else if (Solver==ShallowWater)
            {
                cudaCollideSW<<<Nl*Ncells/Nthread+1,Nthread>>>(pF,pFtemp,pBForce,pVel,pRho,plbmaux);
            }

            real * tmp = pF;
            pF = pFtemp;
            pFtemp = tmp;
            if (Solver==PhaseFieldIce||Solver==PhaseField||Solver==ShallowWater)
            {
                // These solvers have their own macroscopic update, so the streaming
                // stays a separate pass here.
                cudaStream1<<<Nl*Ncells/Nthread+1,Nthread>>>(pF,pFtemp,pBForce,plbmaux);
                //cudaDeviceSynchronize();

                tmp = pF;
                pF = pFtemp;
                pFtemp = tmp;
                if (Solver==PhaseFieldIce)
                {
                    cudaStreamPFI2<<<Ncells/Nthread+1,Nthread>>>(pIsSolid,pF,pFtemp,pBForce,pVel,pRho,plbmaux);
                }
                else if (Solver==PhaseField)
                {
                    cudaStreamPF2<<<Ncells/Nthread+1,Nthread>>>(pIsSolid,pF,pFtemp,pBForce,pVel,pRho,plbmaux);
                }
                else
                {
                    cudaStreamSW2<<<Nl*Ncells/Nthread+1,Nthread>>>(pIsSolid,pF,pFtemp,pBForce,pVel,pRho,plbmaux);
                }
            }
            else
            {
                // Streaming + Rho/Vel/BForce update in a single fused pass.  After
                // the swap pF holds the post-collision populations and pFtemp is the
                // destination the fused kernel streams into; swapping back afterwards
                // leaves pF post-stream, exactly as the old
                // Stream1 / swap / Stream2 sequence did.
                //
                // A user-supplied pStreamCU replaces the fused launch for the
                // NavierStokes solver: it must stream pF into pFtemp and leave the
                // macroscopic fields current; Solve still owns both swaps.  The
                // other solvers keep their own streaming sequence above.
                if (Solver==NavierStokes && pStreamCU!=NULL) (*pStreamCU)((*this),UserData);
                else LaunchFusedStreamMacro(Nneigh,Nl*Ncells/Nthread+1,Nthread,pIsSolid,pF,pFtemp,pBForce,pVel,pRho,plbmaux);
                tmp = pF;
                pF = pFtemp;
                pFtemp = tmp;
            }
        }
        //cudaDeviceSynchronize();
        #else
        //User step.  pStep replaces the whole NavierStokes step below and owns
        //every swap; NULL leaves the three stages individually replaceable.
        if (pStep!=NULL)
        {
            (*pStep)((*this),UserData);
        }
        else
        {
            // Force pass.  It runs before the collision because the collision
            // reads BForce, and the previous streaming pass (StreamSC/StreamMP)
            // has already zeroed it.  A user pass is called for every layer
            // count and accumulates into BForce.
            if (pForce!=NULL) (*pForce)((*this),UserData);
            else if (Nl==1)
            {
                if      (fabs(G[0]) >1.0e-12) ApplyForcesSC();
                else if (fabs(Gs[0])>1.0e-12) ApplyForcesSCSS();
            }
            else
            {
                if ((fabs(G[0])>1.0e-12)||(fabs(G[1])>1.0e-12)) ApplyForcesSCMP();
                else ApplyForcesMP();
            }
            // Collide pass.  pCollide replaces the built-in collide only: the
            // streaming pass below still runs, as it does on the CUDA path.
            // Without a callback, CollideMethod picks the operator: SRT (the
            // default) is CollideSC/CollideMP, MRTD2Q9 and MRTD3Q15 are
            // CollideMRTD2Q9/CollideMP_MRTD2Q9 and
            // CollideMRTD3Q15/CollideMP_MRTD3Q15 (Nl==1 selects the first).
            // The pointer is checked
            // first, so an installed callback is never silently overridden.
            if      (pCollide!=NULL)         (*pCollide)((*this),UserData);
            else if (CollideMethod==MRTD2Q9)
            {
                if (Nl==1) CollideMRTD2Q9();
                else       CollideMP_MRTD2Q9();
            }
            else if (CollideMethod==MRTD3Q15)
            {
                if (Nl==1) CollideMRTD3Q15();
                else       CollideMP_MRTD3Q15();
            }
            else if (Nl==1)                  CollideSC();
            else                             CollideMP();
            // Stream pass, including the Rho/Vel/BForce update.  A user pass
            // owns its swap here, exactly as StreamSC/StreamMP do.
            if      (pStream!=NULL) (*pStream)((*this),UserData);
            else if (Nl==1)         StreamSC();
            else                    StreamMP();
        }
        #endif

        Time += dt;
#ifdef USE_CUDA
        cudaSetClock<<<1,1>>>(plbmaux,++cuda_iter,Time);
#endif
        //std::cout << Time << std::endl;
    }
}

const double Domain::WEIGHTSD2Q5   [ 5] = { 2./6., 1./6., 1./6., 1./6., 1./6 };
const double Domain::WEIGHTSD2Q9   [ 9] = { 4./9., 1./9., 1./9., 1./9., 1./9., 1./36., 1./36., 1./36., 1./36. };
const double Domain::WEIGHTSD3Q15  [15] = { 2./9., 1./9., 1./9., 1./9., 1./9.,  1./9.,  1./9., 1./72., 1./72. , 1./72., 1./72., 1./72., 1./72., 1./72., 1./72.};
const double Domain::WEIGHTSD3Q19  [19] = { 1./3., 1./18., 1./18., 1./18., 1./18., 1./18., 1./18., 1./36., 1./36., 1./36., 1./36., 1./36., 1./36., 1./36., 1./36., 1./36., 1./36., 1./36., 1./36.};
const size_t Domain::OPPOSITED2Q5  [ 5] = { 0, 3, 4, 1, 2 };                                                       ///< Opposite directions (D2Q5) 
const size_t Domain::OPPOSITED2Q9  [ 9] = { 0, 3, 4, 1, 2, 7, 8, 5, 6 };                                           ///< Opposite directions (D2Q9) 
const size_t Domain::OPPOSITED3Q15 [15] = { 0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13};                     ///< Opposite directions (D3Q15)
const size_t Domain::OPPOSITED3Q19 [19] = { 0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17};     ///< Opposite directions (D3Q19)


const Vec3_t Domain::LVELOCD2Q5  [ 5] = { {0,0,0}, {1,0,0}, {0,1,0}, {-1,0,0}, {0,-1,0} };
const Vec3_t Domain::LVELOCD2Q9  [ 9] = { {0,0,0}, {1,0,0}, {0,1,0}, {-1,0,0}, {0,-1,0}, {1,1,0}, {-1,1,0}, {-1,-1,0}, {1,-1,0} };
const Vec3_t Domain::LVELOCD3Q15 [15] =
{
	{ 0, 0, 0}, { 1, 0, 0}, {-1, 0, 0}, { 0, 1, 0}, { 0,-1, 0}, 
	{ 0, 0, 1}, { 0, 0,-1}, { 1, 1, 1}, {-1,-1,-1}, { 1, 1,-1}, 
	{-1,-1, 1}, { 1,-1, 1}, {-1, 1,-1}, { 1,-1,-1}, {-1, 1, 1} 
};
const Vec3_t Domain::LVELOCD3Q19 [19] =
{
	{ 0, 0, 0}, 
    { 1, 0, 0}, {-1, 0, 0}, { 0, 1, 0}, { 0,-1, 0}, { 0, 0, 1}, { 0, 0,-1}, 
    { 1, 1, 0}, {-1,-1, 0}, { 1,-1, 0}, {-1, 1, 0}, { 1, 0, 1}, {-1, 0,-1},
    { 1, 0,-1}, {-1, 0, 1}, { 0, 1, 1}, { 0,-1,-1}, { 0, 1,-1}, { 0,-1, 1}
};
}
#endif
