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

/////////////////////////////LBM CUDA implementation////////////////////

#ifndef MECHSYS_LBM_CUH
#define MECHSYS_LBM_CUH

//Mechsys
#include <mechsys/linalg/matvec.h>

// D2Q9 multiple-relaxation-time collision, shared by the CPU collide in
// flbm/Domain.h (`Domain::CollideMP_MRTD2Q9`) and the CUDA kernel
// `cudaCollideMP_MRTD2Q9` below, so that both backends evaluate exactly the
// same arithmetic.  Every name in this block carries the D2Q9 suffix because
// the matrices written out here are 9x9: there is a second MRT for the D3Q15
// lattice with 15x15 matrices, and the two must not be confused.
//
// This file is included by Domain.h in every build: the arithmetic below is
// host+device and always available, while everything after the USE_CUDA guard
// is CUDA only.
//
// The moment matrix M has the rows (Lallemand-Luo ordering)
//
//   row 0 : density
//   row 1 : energy
//   row 2 : energy square
//   row 3 : x momentum        4 : x energy flux
//   row 5 : y momentum        6 : y energy flux
//   row 7 : normal stress     8 : shear stress
//
// for the MechSys D2Q9 velocity set (LVELOCD2Q9)
//
//   k :  0       1       2       3        4       5       6       7        8
//   C : (0,0)   (1,0)   (0,1)   (-1,0)   (0,-1)  (1,1)   (-1,1)  (-1,-1)  (1,-1)
//
// so that m = M f and f = Minv m.  Both products are written out explicitly
// instead of using a stored 9x9 array: the same inlined code then runs on the
// host and on the device with no constant-memory copy and no aliasing risk, and
// the CPU and GPU paths cannot drift apart.
//
// The D3Q15 counterpart (`MRTForwardD3Q15` and friends, further down) follows
// the same recipe on the 15x15 moment matrix, and the two collides are selected
// per case
// through `Domain::CollideMethod` (`MRTD2Q9` / `MRTD3Q15`) or through the
// collide pointers.  Both are plain MRT: no entropic limiter.
//
// Forcing, shared by both schemes: the momentum rows are relaxed with s_j and
// the source enters as (I - S/2) M F_src, so the source alone carries half of
// dt F when s_j = 1 and all of it when s_j = 0.  The kernel below takes the
// equilibrium velocity as the shared second moment, and the `velshift`
// argument adds dt F/(2 rho) per layer on top of it — the half step of the
// reference scheme's Eq. 11.  With (I - S/2) and that half step together the
// momentum input is exactly dt F at s_j = 1; either half step alone (s_j = 0,
// no shift) also gives dt F, but then the momentum moment is relaxed
// differently.  `Domain::MRTVelShift` is the switch, off by default so a case
// that never sets it keeps the source-only convention.
//
// The relaxation vector is
//
//   S = (s_rho, s_e, s_sai, s_j, s_q, s_j, s_q, s_nu, s_nu)
//
// with s_nu = 1/tau, and the collision is
//
//   f <- f - Minv [ S (M f - m_eq) - dt (I - S/2) (M F_src) - dt C_st ]
//
// which is the standard MRT scheme with Guo forcing (the (I - S/2) factor) plus
// the two model-specific source terms of the pseudopotential MRT literature:
// the improved-forcing term of Li et al. (in M F_src, moments 1 and 2) and the
// surface-tension term C_st (moments 1, 2, 7 and 8).  Both are supplied by the
// caller, which is what keeps this code free of any equation of state.
#ifndef FLBM_HD
#ifdef USE_CUDA
#define FLBM_HD __host__ __device__
#else
#define FLBM_HD
#endif
#endif

namespace FLBM
{




// Momentum-space transform, m = M f.
FLBM_HD inline void MRTForwardD2Q9 (double const f[9], double m[9])
{
    double const d1 = f[1]-f[3];
    double const d2 = f[2]-f[4];
    double const s  = f[5]+f[6]+f[7]+f[8];
    m[0] = f[0]+f[1]+f[2]+f[3]+f[4]+s;
    m[1] = -4.0*f[0]-(f[1]+f[2]+f[3]+f[4])+2.0*s;
    m[2] =  4.0*f[0]-2.0*(f[1]+f[2]+f[3]+f[4])+s;
    m[3] = d1+f[5]-f[6]-f[7]+f[8];
    m[4] = -2.0*d1+f[5]-f[6]-f[7]+f[8];
    m[5] = d2+f[5]+f[6]-f[7]-f[8];
    m[6] = -2.0*d2+f[5]+f[6]-f[7]-f[8];
    m[7] = f[1]-f[2]+f[3]-f[4];
    m[8] = f[5]-f[6]+f[7]-f[8];
}

// Inverse transform, f = Minv m.  Every entry of Minv is a small rational, so
// it is written as such instead of as a decimal constant.
FLBM_HD inline void MRTInverseD2Q9 (double const m[9], double f[9])
{
    double const o9   = m[0]/9.0;
    double const p1_2 = m[1]*(1.0/36.0);
    double const p2_2 = m[2]*(1.0/18.0);
    double const p3_6 = m[3]*(1.0/ 6.0);
    double const p4_6 = m[4]*(1.0/ 6.0);
    double const p5_6 = m[5]*(1.0/ 6.0);
    double const p6_6 = m[6]*(1.0/ 6.0);
    double const p7_4 = m[7]*0.25;
    double const p8_4 = m[8]*0.25;
    f[0] = o9-(m[1]-m[2])/9.0;
    f[1] = o9-p1_2-p2_2+p3_6-p4_6+p7_4;
    f[2] = o9-p1_2-p2_2+p5_6-p6_6-p7_4;
    f[3] = o9-p1_2-p2_2-p3_6+p4_6+p7_4;
    f[4] = o9-p1_2-p2_2-p5_6+p6_6-p7_4;
    f[5] = o9+m[1]*(1.0/18.0)+m[2]*(1.0/36.0)+p3_6+m[4]*(1.0/12.0)+p5_6+m[6]*(1.0/12.0)+p8_4;
    f[6] = o9+m[1]*(1.0/18.0)+m[2]*(1.0/36.0)-p3_6-m[4]*(1.0/12.0)+p5_6+m[6]*(1.0/12.0)-p8_4;
    f[7] = o9+m[1]*(1.0/18.0)+m[2]*(1.0/36.0)-p3_6-m[4]*(1.0/12.0)-p5_6-m[6]*(1.0/12.0)+p8_4;
    f[8] = o9+m[1]*(1.0/18.0)+m[2]*(1.0/36.0)+p3_6+m[4]*(1.0/12.0)-p5_6-m[6]*(1.0/12.0)-p8_4;
}

// Equilibrium moments for density rho and velocity (ux,uy).
FLBM_HD inline void MRTEquilibriumD2Q9 (double const rho, double const ux, double const uy, double meq[9])
{
    double const uu = ux*ux+uy*uy;
    meq[0] = rho;
    meq[1] = rho*(-2.0+3.0*uu);
    meq[2] = rho*( 1.0-3.0*uu);
    meq[3] = rho*ux;
    meq[4] = -rho*ux;
    meq[5] = rho*uy;
    meq[6] = -rho*uy;
    meq[7] = rho*(ux*ux-uy*uy);
    meq[8] = rho*ux*uy;
}

// One-cell MRT collision.  `f` are the populations of one component, `rho` and
// (ux,uy) its macroscopic state, (Fx,Fy) the total force acting on it, `dt` the
// time step, `enrich1`/`enrich2` the improved-forcing source for moments 1 and
// 2 (0 switches it off) and `cst` an extra source per moment (0 switches it
// off).  The result is written to `fn` as the *change* to subtract:
//
//     f_new[k] = f[k] - fn[k]
//
// The `poslim` argument scales that change when a candidate f[k]-fn[k] would
// be negative; Domain::PosLim enables it by default.  It is not an entropic
// scheme.
FLBM_HD inline void MRTCollideD2Q9
(
    double const f[9],
    double const rho, double const ux, double const uy,
    double const Fx,  double const Fy,
    double const dt,
    double const s_rho, double const s_e, double const s_sai,
    double const s_j,   double const s_q, double const s_v,
    double const * frc,
    double const * src,
    double       fn[9],
    bool   const poslim
)
{
    double Sr[9], mf[9], meq[9], Mf[9], ms[9];
    Sr[0] = s_rho;
    Sr[1] = s_e;
    Sr[2] = s_sai;
    Sr[3] = s_j;
    Sr[4] = s_q;
    Sr[5] = s_j;
    Sr[6] = s_q;
    Sr[7] = s_v;
    Sr[8] = s_v;

    MRTForwardD2Q9(f,mf);
    MRTEquilibriumD2Q9(rho,ux,uy,meq);

    // Guo forcing in moment space
    double const uF = ux*Fx+uy*Fy;
    Mf[0] = 0.0;
    Mf[1] =  6.0*uF;
    Mf[2] = -6.0*uF;
    Mf[3] =  Fx;
    Mf[4] = -Fx;
    Mf[5] =  Fy;
    Mf[6] = -Fy;
    Mf[7] =  2.0*(ux*Fx-uy*Fy);
    Mf[8] =  ux*Fy+uy*Fx;

    // Two optional caller arrays, both NULL for the plain MRT operator:
    //
    //   frc[k]  extra force moments.  They join Mf inside the (I - S/2) factor,
    //           which is where the reference scheme puts a forcing correction,
    //           so the caller writes the moment itself and not a rate: the
    //           relaxation factor is this routine's business.
    //   src[k]  extra source moments outside that factor, integrated exactly as
    //           the caller writes them.  Here the caller does own whatever
    //           relaxation factor its own scheme wants.
    for (size_t k=0;k<9;++k)
        ms[k] = Sr[k]*(mf[k]-meq[k])
              - dt*(1.0-0.5*Sr[k])*Mf[k]
              - dt*(1.0-0.5*Sr[k])*((frc!=NULL)?frc[k]:0.0)
              - dt*((src!=NULL)?src[k]:0.0);

    MRTInverseD2Q9(ms,fn);

    // Optional positivity limiter.  `fn` is the change to subtract, so the
    // candidate post-collision population is f[k]-fn[k].  When that would go
    // negative, scale the whole change by the largest factor in [0,1] that
    // keeps every population non-negative whenever the pre-collision state is
    // non-negative.  The full delta is scaled, so a nonzero mass moment in an
    // optional frc/src is also scaled; with zero mass moments (the SC model)
    // the local density is unchanged.  This is a local fallback, enabled by
    // Domain::PosLim by default; away from a negative candidate it leaves the
    // operator unchanged.
    if (poslim)
    {
        double theta = 1.0;
        for (size_t k=0;k<9;++k)
        {
            double const delta = fn[k];
            if (delta<=0.0) continue;
            if (f[k]<=0.0) { theta = 0.0; break; }
            double const r = f[k]/delta;
            if (r<theta) theta = r;
        }
        if (theta<1.0)
            for (size_t k=0;k<9;++k) fn[k] *= theta;

        // Match the SRT multiphase fallback: if a candidate is still negative
        // (possible when the pre-collision f[k] was already negative, because
        // the scaling above cannot make such a direction positive), set that
        // population to zero rather than leaving it at the old negative value.
        for (size_t k=0;k<9;++k)
            if (f[k]-fn[k]<0.0) fn[k] = f[k];
    }
}


// ---------------------------------------------------------------------------
// D3Q15
// ---------------------------------------------------------------------------
// The same construction on the 15x15 moment matrix; the transforms below are
// its exact rational rows, and the library keeps no matrix itself (the
// reference table lives in the test, tflbm/tclbm10.cu).  Its rows are
//
//   m = (rho, e, e2, jx, qx, jy, qy, jz, qz, Nxx, Nyy-Nzz, Pxy, Pyz, Pxz, Txyz)
//
// with Nxx = 3 c_x^2 - |c|^2, Nyy-Nzz = c_y^2 - c_z^2 and Txyz = c_x c_y c_z.
// The relaxation vector is
//
//   S = (s_rho, s_e, s_sai, s_j, s_q, s_j, s_q, s_j, s_q, s_nu x5, s_pi)
//
// with the five stress rows sharing s_nu = 1/tau and Txyz relaxing at s_pi.
// The collision is the same expression as D2Q9 above,
//
//   f <- f - Minv [ S (M f - m_eq) - dt (I - S/2) (M F_src) ]
//
// with the Guo source F_src_k = W_k [3 (c_k-u).F + 9 (c_k.u)(c_k.F)], and then
//
//   f_new[k] = f[k] - fn[k]
//
// like the D2Q9 collide.  It carries no entropic limiter and none of the
// pseudopotential source terms: this is the plain D3Q15 MRT collide, and it is
// the only MRT here whose moment matrix is D3Q15.
//
// The expressions below are the exact rational rows of that matrix and of its
// inverse, grouped so that the shared diagonal sums appear once; they are the
// code a 15x15 matrix-vector product would produce, without the matrix.
FLBM_HD inline void MRTForwardD3Q15 (double const f[15], double m[15])
{
    double const d0  = f[7]-f[8];
    double const d1  = f[9]-f[10];
    double const d2  = f[11]-f[12];
    double const d3  = f[13]-f[14];
    double const s01 = f[7]+f[8];
    double const s23 = f[9]+f[10];
    double const s45 = f[11]+f[12];
    double const s67 = f[13]+f[14];
    double const ax  = f[1]+f[2];
    double const ay  = f[3]+f[4];
    double const az  = f[5]+f[6];
    double const dg  = s01+s23+s45+s67;      // the eight diagonals
    double const dx  = d0+d1+d2+d3;          // c_x of the diagonals, +-1
    double const dy  = d0+d1-d2-d3;          // c_y
    double const dz  = d0-d1+d2-d3;          // c_z
    m[0]  = f[0]+ax+ay+az+dg;
    m[1]  = -2.0*f[0]-ax-ay-az+dg;
    m[2]  = 16.0*f[0]-4.0*(ax+ay+az)+dg;
    m[3]  = f[1]-f[2]+dx;
    m[4]  = -4.0*f[1]+4.0*f[2]+dx;
    m[5]  = f[3]-f[4]+dy;
    m[6]  = -4.0*f[3]+4.0*f[4]+dy;
    m[7]  = f[5]-f[6]+dz;
    m[8]  = -4.0*f[5]+4.0*f[6]+dz;
    m[9]  = 2.0*ax-ay-az;
    m[10] = ay-az;
    m[11] = s01+s23-s45-s67;
    m[12] = s01-s23-s45+s67;
    m[13] = s01-s23+s45-s67;
    m[14] = d0-d1-d2+d3;
}

// Inverse transform, f = Minv m.  Every entry is a small rational, so it is
// written as such.  `a` is shared by the six axis rows, `b` by the eight
// diagonals, and (x1,x2), (y1,y2), (z1,z2) are the momentum/energy-flux pairs
// whose sums with weights (1,1/4) are the diagonal groups.
FLBM_HD inline void MRTInverseD3Q15 (double const m[15], double f[15])
{
    double const a  = m[0]*(1.0/15.0)-m[1]*(1.0/18.0)-m[2]*(1.0/90.0);
    double const b  = m[0]*(1.0/15.0)+m[1]*(1.0/18.0)+m[2]*(1.0/360.0);
    double const x1 = m[3]*0.1;
    double const x2 = m[4]*0.1;
    double const y1 = m[5]*0.1;
    double const y2 = m[6]*0.1;
    double const z1 = m[7]*0.1;
    double const z2 = m[8]*0.1;
    double const cx = x1+0.25*x2;
    double const cy = y1+0.25*y2;
    double const cz = z1+0.25*z2;
    double const qx = m[9]*(1.0/12.0);
    double const qy = m[10]*0.25;
    double const d  = m[11]*0.125;
    double const e  = m[12]*0.125;
    double const g  = m[13]*0.125;
    double const h  = m[14]*0.125;
    f[0]  = m[0]*(1.0/15.0)-m[1]*(1.0/9.0)+m[2]*(2.0/45.0);
    f[1]  = a+x1-x2+m[9]*(1.0/6.0);
    f[2]  = a-x1+x2+m[9]*(1.0/6.0);
    f[3]  = a+y1-y2-qx+qy;
    f[4]  = a-y1+y2-qx+qy;
    f[5]  = a+z1-z2-qx-qy;
    f[6]  = a-z1+z2-qx-qy;
    f[7]  = b+cx+cy+cz+d+e+g+h;
    f[8]  = b-cx-cy-cz+d+e+g-h;
    f[9]  = b+cx+cy-cz+d-e-g-h;
    f[10] = b-cx-cy+cz+d-e-g+h;
    f[11] = b+cx-cy+cz-d-e+g-h;
    f[12] = b-cx+cy-cz-d-e+g+h;
    f[13] = b+cx-cy-cz-d+e-g+h;
    f[14] = b-cx+cy+cz-d+e-g-h;
}


// Equilibrium moments for density rho and velocity (ux,uy,uz).
FLBM_HD inline void MRTEquilibriumD3Q15 (double const rho, double const ux, double const uy, double const uz, double meq[15])
{
    double const uu = ux*ux+uy*uy+uz*uz;
    meq[0]  = rho;
    meq[1]  = rho*( uu-1.0);
    meq[2]  = rho*(1.0-5.0*uu);
    meq[3]  = rho*ux;
    meq[4]  = -rho*ux*(7.0/3.0);
    meq[5]  = rho*uy;
    meq[6]  = -rho*uy*(7.0/3.0);
    meq[7]  = rho*uz;
    meq[8]  = -rho*uz*(7.0/3.0);
    meq[9]  = rho*(2.0*ux*ux-uy*uy-uz*uz);
    meq[10] = rho*(uy*uy-uz*uz);
    meq[11] = rho*ux*uy;
    meq[12] = rho*uy*uz;
    meq[13] = rho*ux*uz;
    meq[14] = 0.0;
}

// One-cell D3Q15 MRT collision.  Same contract as MRTCollideD2Q9: `f` are the
// populations of one component, `rho` and (ux,uy,uz) its macroscopic state,
// (Fx,Fy,Fz) the force acting on it, `dt` the time step, `s_v` = 1/tau the rate
// of the five stress moments and `s_pi` that of the third-order moment.  The
// result is written to `fn` as the change to subtract, f_new[k] = f[k]-fn[k].
FLBM_HD inline void MRTCollideD3Q15
(
    double const f[15],
    double const rho, double const ux, double const uy, double const uz,
    double const Fx,  double const Fy,  double const Fz,
    double const dt,
    double const s_rho, double const s_e, double const s_sai,
    double const s_j,   double const s_q,
    double const s_v,   double const s_pi,
    double const * frc,
    double const * src,
    double       fn[15]
)
{
    double Sr[15], mf[15], meq[15], Mf[15], ms[15];
    Sr[0]  = s_rho;
    Sr[1]  = s_e;
    Sr[2]  = s_sai;
    Sr[3]  = s_j;
    Sr[4]  = s_q;
    Sr[5]  = s_j;
    Sr[6]  = s_q;
    Sr[7]  = s_j;
    Sr[8]  = s_q;
    Sr[9]  = s_v;
    Sr[10] = s_v;
    Sr[11] = s_v;
    Sr[12] = s_v;
    Sr[13] = s_v;
    Sr[14] = s_pi;

    MRTForwardD3Q15(f,mf);
    MRTEquilibriumD3Q15(rho,ux,uy,uz,meq);

    // Guo forcing in moment space.  Rows 0 and 14 have no forcing, the
    // momentum rows get F itself, the energy-flux rows -7/3 F and the stress
    // rows the symmetric combinations below.
    double const uF = ux*Fx+uy*Fy+uz*Fz;
    Mf[0]  = 0.0;
    Mf[1]  =  2.0*uF;
    Mf[2]  = -10.0*uF;
    Mf[3]  = Fx;
    Mf[4]  = -Fx*(7.0/3.0);
    Mf[5]  = Fy;
    Mf[6]  = -Fy*(7.0/3.0);
    Mf[7]  = Fz;
    Mf[8]  = -Fz*(7.0/3.0);
    Mf[9]  = 2.0*(2.0*Fx*ux-Fy*uy-Fz*uz);
    Mf[10] = 2.0*(Fy*uy-Fz*uz);
    Mf[11] = Fx*uy+Fy*ux;
    Mf[12] = Fy*uz+Fz*uy;
    Mf[13] = Fx*uz+Fz*ux;
    Mf[14] = 0.0;

    // src is the caller's extra moment space source (NULL for the plain MRT),
    // integrated like the Guo source without any relaxation factor.
    for (size_t k=0;k<15;++k)
        ms[k] = Sr[k]*(mf[k]-meq[k])
              - dt*(1.0-0.5*Sr[k])*Mf[k]
              - dt*(1.0-0.5*Sr[k])*((frc!=NULL)?frc[k]:0.0)
              - dt*((src!=NULL)?src[k]:0.0);

    MRTInverseD3Q15(ms,fn);
}


} // namespace FLBM

#ifdef USE_CUDA

namespace FLBM
{
struct lbm_aux
{
    size_t     Nl;          ///< Number of Lattices
    size_t     Nneigh;      ///< Number of Neighbors
    size_t     NCPairs;     ///< Number of cell pairs
    size_t     Nx;          ///< Integer vector with the dimensions of the LBM domain
    size_t     Ny;          ///< Integer vector with the dimensions of the LBM domain
    size_t     Nz;          ///< Integer vector with the dimensions of the LBM domain
    size_t     Ncells;      ///< Integer vector with the dimensions of the LBM domain
    size_t     Op[27];      ///< Array with the opposite directions for bounce back calculation
    size_t     iter;        ///< counter for the number of iterations
    real3      C[27];       ///< Collection of discrete velocity vectors
    real       EEk[27];     ///< Dyadic product of discrete velocities for LES calculation
    real       W[27];       ///< Collection of discrete weights
    real       Tau[3];      ///< Collection of characteristic collision times
    real       Cs;          ///< Lattice speed
    real       Sc;          ///< Smagorinsky constant
    bool       PosLim;      ///< MRT D2Q9: scale the collision delta and zero-clamp residual negative candidates
    real       dx;          ///< grid size
    real       dt;          ///< time step
    real       Time;        ///< Time clock
    //These parameters are for the SW solver;
    real       g;           ///< Gravity acceleration
    //These parameters are for Shan Chen type of simulations
    real       G[2];        ///< Collection of cohesive constants for multiphase simulation
    real       Gs[2];       ///< Collection of cohesive constants for multiphase simulation
    real       Rhoref[2];   ///< Collection of cohesive constants for multiphase simulation
    real       Psi[2];      ///< Collection of cohesive constants for multiphase simulation
    real       Gmix;        ///< Repulsion constant for multicomponent simulation
    //These parameters are for the Phase Field Ice model 0 solid 1 liquid 2 gas
    real       rho[3];      ///< Density of the phases
    real       cap[3];      ///< Heat capcity for each phase
    real       kap[3];      ///< heat conductivity for each phase    
    real       thick;       ///< thickness of the phase field interfase;
    real       sigma;       ///< surface tension of the interfase
    real       Ts;          ///< Solidus temperature
    real       Tl;          ///< Liquidus temperature
    real       L;           ///< Latent heat
};

__device__ __inline__ real FeqFluid(size_t const & k, real const & rho, real3 const & vel, lbm_aux const * lbmaux)
{
    real VdotV = dotreal3(vel,vel);
    real VdotC = dotreal3(vel,lbmaux[0].C[k]);
    real Cs    = lbmaux[0].Cs;
    return lbmaux[0].W[k]*rho*(1.0 + 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs));
}

__device__ __inline__ real FeqSW   (size_t const & k, real const & h  , real3 const & vel, lbm_aux const * lbmaux)
{    
    real Cs    = lbmaux[0].Cs;
    real VdotV = dotreal3(vel,vel)/(Cs*Cs);
    real VdotC = dotreal3(vel,lbmaux[0].C[k])/Cs;
    if (k==0)
    {
        return h - 5.0/6.0*lbmaux[0].g*h*h/(Cs*Cs) - 2.0/3.0*h*VdotV;
    }
    else
    {
        return lbmaux[0].W[k]*h*(1.5*lbmaux[0].g*h/(Cs*Cs) + 3.0*VdotC + 4.5*VdotC*VdotC - 1.5*VdotV);
    }
}

// ---------------------------------------------------------------------------
// Layout of the distribution-function buffers (F and Ftemp).
//
// Each buffer holds Nl*Nneigh planes of Ncells values.  Population k of cell ic
// (a *local* cell index, 0 <= ic < Ncells) of lattice il lives at
//
//     F[(il*Nneigh + k)*Ncells + ic]
//
// that is, the direction index varies slowest: a structure of arrays.
//
// This used to be the other way round, F[ic*Nneigh + k], which keeps the
// populations of one cell contiguous.  That is pleasant on a CPU but bad on a
// GPU: for a fixed direction k, consecutive threads then read addresses
// Nneigh*8 bytes apart, so a 32-thread warp touches 32 different 128 byte
// sectors (D3Q15: 32*120 = 3840 bytes) in order to use 8 bytes out of each.
// With the direction-major layout a warp reading a fixed k is perfectly
// contiguous, and one sector serves 16 consecutive threads instead of one.
//
// The DRAM traffic is identical either way -- every value is still read exactly
// once -- so this is purely about transaction/sector efficiency.  That is why
// the win is large even though these kernels are nowhere near bandwidth bound.
// Measured on this machine's RTX A6000 for the fused streaming kernel at 192^3
// D3Q15 in double precision: 25.45 -> 4.19 ms/step, 6.07x, with bit-for-bit
// identical results.  Padding the per-cell block to a power of two (16 for
// D3Q15) changed nothing, which confirms the cause is coalescing rather than
// address arithmetic.
//
// On-disk files (hdf5/xmf) still store the populations cell-contiguously: the
// conversion happens in Domain::InitDevice and Domain::Save, and host code that
// uses the public F[il][nx][ny][nz][k] arrays is unaffected.
// ---------------------------------------------------------------------------
__host__ __device__ __forceinline__ size_t FIDX (size_t Ncells, size_t Nneigh, size_t il, size_t k, size_t ic)
{
    return (il*Nneigh + k)*Ncells + ic;
}

__global__ void cudaCheckUpLoad (lbm_aux const * lbmaux)
{
    /*
    printf("Nl          %lu \n",  lbmaux[0].Nl     );
    printf("Nneigh      %lu \n",  lbmaux[0].Nneigh );
    printf("NCP         %lu \n",  lbmaux[0].NCPairs);
    printf("Dim      %d %lu \n",0,lbmaux[0].Nx );
    printf("Dim      %d %lu \n",1,lbmaux[0].Ny );
    printf("Dim      %d %lu \n",2,lbmaux[0].Nz );
    printf("Ncells      %lu \n"  ,lbmaux[0].Ncells );
    printf("Sc          %f \n"   ,lbmaux[0].Sc );
    printf("Cs          %f \n"   ,lbmaux[0].Cs );
    printf("dx          %f \n"   ,lbmaux[0].dx );
    printf("dt          %f \n"   ,lbmaux[0].dt );
    
    for (size_t i=0;i < lbmaux[0].Nl;i++)
    {
        printf("Tau     %d %f \n",  i, lbmaux[0].Tau[i]   );
        printf("G       %d %f \n",  i, lbmaux[0].G[i]     );
        printf("Gs      %d %f \n",  i, lbmaux[0].Gs[i]    );
    }

    for (size_t i=0;i < lbmaux[0].Nneigh;i++)
    {
        printf("C      %d %f %f %f \n",i,lbmaux[0].C[i].x,lbmaux[0].C[i].y,lbmaux[0].C[i].z);
    }
    for (size_t i=0;i < lbmaux[0].Nneigh;i++)
    {
        printf("Wk     %d %f       \n",i,lbmaux[0].W[i]);
        printf("EEk    %d %f       \n",i,lbmaux[0].EEk[i]);
        printf("Op     %d %lu      \n",i,lbmaux[0].Op[i]);
    }

    //real Feq = FeqFluid(3,1.0,(real3)(0.2,0.0,0.0),lbmaux);
    //printf(" %f \n",Feq);
    */
}

// Sets the device-side clock explicitly.  The host owns the simulation clock;
// incrementing here as well as in the host Solve would advance the same clock
// twice (and leave the host/device copies out of step).
__global__ void cudaSetClock (lbm_aux * lbmaux, size_t iter, real Time)
{
    if (threadIdx.x==0&&blockIdx.x==0)
    {
        lbmaux[0].iter = iter;
        lbmaux[0].Time = Time;
    }
}

// ---------------------------------------------------------------------------
// Fused streaming + macroscopic update.
//
// The original per-step sequence for the Navier-Stokes / Advection-Diffusion
// solvers was
//     cudaStream1(...)   // scatter: Ftemp[in][k] = F[ic][k], in = ic + C[k]
//     swap(F,Ftemp)
//     cudaStream2(...)   // re-reads F: Rho, Vel, reset BForce
// i.e. the whole distribution array was streamed twice, and the second pass
// re-read it purely to sum the populations.
//
// Streaming is a pure lattice translation, so the scatter is exactly the gather
//     F[ic][k] = Fpost[ic - C[k]][k]
// Writing it as a gather lets one thread own one destination cell, so the
// translation, the Rho/Vel accumulation and the BForce reset all share a single
// pass over memory.  This removes one full read plus one full write of the
// distribution array per time step.
//
// The F write is unconditional (solid cells take part in the stream, carrying
// the bounce-back populations written by the collide kernel); only the Rho/Vel
// store is restricted to fluid cells, exactly as cudaStream2 did.
// ---------------------------------------------------------------------------
template <size_t NN>
__global__ void cudaFusedStreamMacro (bool const * __restrict__ IsSolid, real const * __restrict__ Fpost, real * __restrict__ F,
        real3 * __restrict__ BForce, real3 * __restrict__ Vel, real * __restrict__ Rho, lbm_aux const * __restrict__ lbmaux)
{
    const size_t Nneigh = (NN>0) ? NN : lbmaux[0].Nneigh;
    const size_t Nx     = lbmaux[0].Nx;
    const size_t Ny     = lbmaux[0].Ny;
    const size_t Nz     = lbmaux[0].Nz;
    const size_t Ncells = lbmaux[0].Ncells;
    const size_t Nxy    = Nx*Ny;
    const real   Cs     = lbmaux[0].Cs;

    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Nl*Ncells) return;

    size_t icx =  ic%Nx;
    size_t icy = (ic/Nx)%Ny;
    size_t icz = (ic/Nxy)%Nz;
    size_t icl =  ic/Ncells;

    BForce[ic] = make_real3(0.0,0.0,0.0);
    Rho    [ic] = 0.0;
    Vel    [ic] = make_real3(0.0,0.0,0.0);

    const size_t ic0 = ic - icl*Ncells;   // local cell index within the lattice
    real  rho = 0.0;
    real3 vel = make_real3(0.0,0.0,0.0);

    #pragma unroll
    for (size_t k=0;k<Nneigh;k++)
    {
        // Periodic wrap.  (icx - Cx) lies in (-Nx, 2Nx) for every supported
        // lattice, so at most one adjustment is needed per axis.  An integer
        // modulo by a run-time divisor costs ~20 instructions, and this loop
        // runs three of them per discrete velocity, i.e. 45 per cell.
        int inx = (int)icx - (int)lbmaux[0].C[k].x;
        int iny = (int)icy - (int)lbmaux[0].C[k].y;
        int inz = (int)icz - (int)lbmaux[0].C[k].z;
        if (inx<0) inx += (int)Nx; else if (inx>=(int)Nx) inx -= (int)Nx;
        if (iny<0) iny += (int)Ny; else if (iny>=(int)Ny) iny -= (int)Ny;
        if (inz<0) inz += (int)Nz; else if (inz>=(int)Nz) inz -= (int)Nz;
        size_t in0 = (size_t)inx + (size_t)iny*Nx + (size_t)inz*Nxy;
        real   f   = Fpost[FIDX(Ncells,Nneigh,icl,k,in0)];
        F[FIDX(Ncells,Nneigh,icl,k,ic0)] = f;
        rho        += f;
        vel         = vel + f*lbmaux[0].C[k];
    }

    if (!IsSolid[ic])
    {
        Rho[ic] = rho;
        Vel[ic] = Cs/rho*vel;
    }
}

// cudaCollideSC<NN>
//
// NN : number of discrete velocities, known at compile time so that the
//      population loops are fully unrolled and NonEq[] is kept in registers
//      instead of being spilled to local memory (the loop bound used to be the
//      run-time value lbmaux[0].Nneigh, which forced a 216 byte local frame).
//      NN==0 keeps the previous run-time bounded behaviour.
template <size_t NN>
__global__ void cudaCollideSC(bool const * __restrict__ IsSolid, real * __restrict__ F, real * __restrict__ Ftemp,
        real3 const * __restrict__ BForce, real3 const * __restrict__ Vel, real const * __restrict__ Rho,
        lbm_aux const * __restrict__ lbmaux)
{
    const size_t Nneigh = (NN>0) ? NN : lbmaux[0].Nneigh;
    const size_t Ncells = lbmaux[0].Ncells;
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Ncells) return;

    if (!IsSolid[ic])
    {
        const real  dt   = lbmaux[0].dt;
        const real  Cs   = lbmaux[0].Cs;
        const real  Cs2  = Cs*Cs;
        const real  tau0 = lbmaux[0].Tau[0];
        const real  Sc   = lbmaux[0].Sc;
        const real  rho  = Rho[ic];

        real3 vel = Vel[ic]+dt*(tau0/rho)*BForce[ic];
        real  tau = tau0;

        real  NonEq[(NN>0)?NN:27];
        real  Q = 0.0;

        // Loop invariants of the equilibrium distribution.  Fc is exactly the
        // sub-expression the compiler used to common out of FeqFluid, so naming
        // it costs nothing and keeps the arithmetic identical.
        const real VdotV = dotreal3(vel,vel);
        const real Fc    = 1.5*VdotV/Cs2;
        // The two per-direction divisions are replaced by products with the
        // loop-invariant reciprocals.  Not bit-for-bit identical with the
        // literal division (each quotient may move by <=1 ulp), but it removes
        // 2 double divisions per discrete velocity per cell, which is a real
        // cost on GPUs that run FP64 at a reduced rate.
        const real iCs   = 1.0/Cs;
        const real iCs2  = 1.0/Cs2;
        #pragma unroll
        for (size_t k=0;k<Nneigh;k++)
        {
            // Same as FeqFluid(k,rho,vel,lbmaux) with the invariants hoisted.
            real VdotC = dotreal3(vel,lbmaux[0].C[k]);
            real Feq   = lbmaux[0].W[k]*rho*(1.0 + 3.0*VdotC*iCs + 4.5*VdotC*VdotC*iCs2 - Fc);
            NonEq[k]   = F[FIDX(Ncells,Nneigh,0,k,ic)] - Feq;
            Q         += NonEq[k]*NonEq[k]*lbmaux[0].EEk[k];
        }
        Q = sqrt(2.0*Q);
        tau = 0.5*(tau+sqrt(tau*tau + 6.0*Q*Sc/rho));
        // tau is fixed for this cell, so a single reciprocal replaces the Nneigh
        // divisions below (`x/tau` -> `x*itau`; each quotient may move <=1 ulp).
        const real itau = 1.0/tau;

        bool valid = true;
        real alpha = 1.0;
        size_t numit = 0;
        while (valid&&numit<2)
        {
            valid = false;
            #pragma unroll
            for (size_t k=0;k<Nneigh;k++)
            {
                Ftemp[FIDX(Ncells,Nneigh,0,k,ic)] = F[FIDX(Ncells,Nneigh,0,k,ic)] - alpha*(NonEq[k]*itau);
                if (Ftemp[FIDX(Ncells,Nneigh,0,k,ic)]<0.0)
                {
                    real temp = tau*F[FIDX(Ncells,Nneigh,0,k,ic)]/(NonEq[k]);
                    if (temp<alpha) alpha = temp;
                    valid = true;
                }
            }
            if (valid) numit++;
        }
    }
    else
    {
        #pragma unroll
        for (size_t k=0;k<Nneigh;k++)
        {
            Ftemp[FIDX(Ncells,Nneigh,0,k,ic)] = F[FIDX(Ncells,Nneigh,0,lbmaux[0].Op[k],ic)];
        }
    }
}

// cudaCollideMP<NN> -- multi-component / multiphase collision.
// Same treatment as cudaCollideSC: compile-time Nneigh, fully unrolled loops,
// __restrict__ pointers and hoisted loop invariants.
template <size_t NN>
__global__ void cudaCollideMP(bool const * __restrict__ IsSolid, real * __restrict__ F, real * __restrict__ Ftemp,
        real3 const * __restrict__ BForce, real3 const * __restrict__ Vel, real const * __restrict__ Rho,
        lbm_aux const * __restrict__ lbmaux)
{
    const size_t Nneigh = (NN>0) ? NN : lbmaux[0].Nneigh;
    const real   Cs0    = lbmaux[0].Cs;
    const size_t Ncells = lbmaux[0].Ncells;
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=Ncells) return;

    real3 Vmix = make_real3(0.0,0.0,0.0);
    real  den  = 0.0;
    for(size_t il=0;il<lbmaux[0].Nl;il++)
    {
        Vmix = Vmix + (Rho[ic+il*Ncells]/lbmaux[0].Tau[il])*Vel[ic+il*Ncells];
        den  = den  + Rho[ic+il*Ncells]/lbmaux[0].Tau[il];
    }
    Vmix = Vmix/den;

    for(size_t il=0;il<lbmaux[0].Nl;il++)
    {
        if (!IsSolid[ic+il*Ncells])
        {
            real  rho   = Rho[ic+il*Ncells];
            real3 vel   = Vmix + (lbmaux[0].dt*lbmaux[0].Tau[il]/rho)*BForce[ic+il*Ncells];
            real  VdotV = dotreal3(vel,vel);
            real  tau   = lbmaux[0].Tau[il];
            // tau is fixed for this cell, so a single reciprocal replaces the Nneigh
            // divisions below (`x/tau` -> `x*itau`; each quotient may move <=1 ulp).
            const real itau = 1.0/tau;
            const real Fc    = 1.5*VdotV/(Cs0*Cs0);
            const real iCs   = 1.0/Cs0;
            const real iCs2  = 1.0/(Cs0*Cs0);
            bool valid = true;
            real alphal = 1.0;
            real alphat = 1.0;
            size_t numit = 0;
            while (valid)
            {
                numit++;
                valid = false;
                alphal = alphat;
                #pragma unroll
                for (size_t k=0;k<Nneigh;k++)
                {
                    real VdotC = dotreal3(vel,lbmaux[0].C[k]);
                    real Feq   = lbmaux[0].W[k]*rho*(1.0 + 3.0*VdotC*iCs + 4.5*VdotC*VdotC*iCs2 - Fc);
                    size_t idx = FIDX(Ncells,Nneigh,il,k,ic);
                    Ftemp[idx] = F[idx] - alphal*(F[idx]-Feq)*itau;
                    if (Ftemp[idx]<0.0&&numit<2)
                    {
                        real temp = tau*fabs(F[idx]/(F[idx]-Feq));
                        if (temp<alphat) alphat = temp;
                        valid = true;
                    }
                    if (Ftemp[idx]<0.0&&numit>=2)
                    {
                        Ftemp[idx] = 0.0;
                    }
                }
            }
        }
        else
        {
            #pragma unroll
            for (size_t k=0;k<Nneigh;k++)
            {
                Ftemp[FIDX(Ncells,Nneigh,il,k,ic)] = F[FIDX(Ncells,Nneigh,il,lbmaux[0].Op[k],ic)];
            }
        }
    }
}

// cudaCollideAD<NN> -- advection-diffusion collision.
template <size_t NN>
__global__ void cudaCollideAD(bool const * __restrict__ IsSolid, real * __restrict__ F, real * __restrict__ Ftemp,
        real3 const * __restrict__ BForce, real3 const * __restrict__ Vel, real const * __restrict__ Rho,
        lbm_aux const * __restrict__ lbmaux)
{
    const size_t Nneigh = (NN>0) ? NN : lbmaux[0].Nneigh;
    const real   Cs0    = lbmaux[0].Cs;
    const real   Cs2    = Cs0*Cs0;
    const size_t Ncells = lbmaux[0].Ncells;
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=Ncells) return;

    for(size_t il=0;il<lbmaux[0].Nl;il++)
    {
        if (!IsSolid[ic+il*Ncells])
        {
            real  rho   = Rho[ic+il*Ncells];
            real3 vel   = Vel[ic] + (lbmaux[0].dt*lbmaux[0].Tau[il]/Rho[ic])*BForce[ic+il*Ncells]; // ic for the velocity because for the AD
                                                                                                   // solver only velocity of phase 0 is
                                                                                                   // important
            real  VdotV = dotreal3(vel,vel);
            real  tau   = lbmaux[0].Tau[il];
            // tau is fixed for this cell, so a single reciprocal replaces the Nneigh
            // divisions below (`x/tau` -> `x*itau`; each quotient may move <=1 ulp).
            const real itau = 1.0/tau;
            const real Fc = 1.5*VdotV/Cs2;
            const real iCs   = 1.0/Cs0;
            const real iCs2  = 1.0/(Cs0*Cs0);
            bool valid = true;
            real alpha = 1.0;
            size_t numit = 0;
            while (valid&&numit<2)
            {
                valid = false;
                #pragma unroll
                for (size_t k=0;k<Nneigh;k++)
                {
                    real VdotC = dotreal3(vel,lbmaux[0].C[k]);
                    real Feq   = lbmaux[0].W[k]*rho*(1.0 + 3.0*VdotC*iCs + 4.5*VdotC*VdotC*iCs2 - Fc);
                    size_t idx = FIDX(Ncells,Nneigh,il,k,ic);
                    real denom = F[idx]-Feq;
                    Ftemp[idx] = F[idx] - alpha*denom*itau;
                    if (Ftemp[idx]<0.0)
                    {
                        // Guard the entropic limiter.  The original expression
                        // tau*F/(F-Feq) is -inf when a negative population
                        // coincides with F==Feq, and the next alpha*(F-Feq)
                        // becomes NaN.  For the passive scalar layer (il==1)
                        // clamp the offending population to zero.
                        if (denom>0.0)
                        {
                            real temp = tau*F[idx]/denom;
                            if (temp>0.0)
                            {
                                if (temp<alpha) alpha = temp;
                            }
                            else if (il==1)
                            {
                                Ftemp[idx] = 0.0;
                            }
                        }
                        else if (il==1)
                        {
                            Ftemp[idx] = 0.0;
                        }
                        valid = true;
                    }
                }
                if (valid) numit++;
            }
            if (il==1)
            {
                #pragma unroll
                for (size_t k=0;k<Nneigh;k++)
                {
                    size_t idx = FIDX(Ncells,Nneigh,il,k,ic);
                    if (Ftemp[idx]<0.0) Ftemp[idx] = 0.0;
                }
            }
        }
        else
        {
            #pragma unroll
            for (size_t k=0;k<Nneigh;k++)
            {
                Ftemp[FIDX(Ncells,Nneigh,il,k,ic)] = F[FIDX(Ncells,Nneigh,il,lbmaux[0].Op[k],ic)];
            }
        }
    }
}

__global__ void cudaCollidePFI(bool const * IsSolid, real * F, real * Ftemp, real3 * BForce, real3 * Vel, real * Rho, lbm_aux const * lbmaux)
{
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Ncells) return;

    real Cs    = lbmaux[0].Cs;
    size_t icx = ic%lbmaux[0].Nx;
    size_t icy = (ic/lbmaux[0].Nx)%lbmaux[0].Ny;
    size_t icz = (ic/(lbmaux[0].Nx*lbmaux[0].Ny))%lbmaux[0].Nz;


    //Phase field variables
    real3 vel   = Vel[ic]; // it is ic since only the velocity of the first layer is relavant
    real  phi   = Rho[ic+1*lbmaux[0].Ncells];
    real3 dFdt  = (phi*vel - Vel[ic+1*lbmaux[0].Ncells])/lbmaux[0].dt; //Here we will use the Vel of lattice one as a temporal variable for the
                                                                       //phase field flux
    real lambda = 4.0*phi*(1.0-phi)/lbmaux[0].thick;
    real a      = 1.5*lbmaux[0].sigma*lbmaux[0].thick;
    real b      = 12.0*lbmaux[0].sigma/lbmaux[0].thick;

    // Enthalpy variables
    real H    = Rho[ic + 2*lbmaux[0].Ncells];
    real Hs   = lbmaux[0].Ts*lbmaux[0].cap[0];
    real Hl   = lbmaux[0].Tl*lbmaux[0].cap[1]+lbmaux[0].L;
    real fl   = Vel[ic+2*lbmaux[0].Ncells].x; //For now the x component of this vector will hold the liquid fraction;
    real fs   = 1.0-fl;
    real fla  = Vel[ic+2*lbmaux[0].Ncells].y; //For now the x component of this vector will hold the liquid fraction;
    real dfdt = -(fl-fla)/lbmaux[0].dt;

    real Cp   = phi*(fs*lbmaux[0].cap[0] + fl*lbmaux[0].cap[1])+fl*(1.0-phi)*lbmaux[0].cap[2];
    real Temp = H/Cp;
    if      (H>=Hs&&H<=Hl) Temp = lbmaux[0].Ts + (H-Hs)/(Hl-Hs)*(lbmaux[0].Tl-lbmaux[0].Ts);
    else if (H>Hl)         Temp = lbmaux[0].Tl + (H-Hl)/Cp;

    //Density variables
    real rho  = phi*(fs*lbmaux[0].rho[0] + fl*lbmaux[0].rho[1])+fl*(1.0-phi)*lbmaux[0].rho[2];
    real pre  = Rho[ic];
    real S    = Vel[ic+2*lbmaux[0].Ncells].z;
    
    //Gradients
    real3 gradphi = make_real3(0.0,0.0,0.0);
    real3 gradrho = make_real3(0.0,0.0,0.0);
    real3 gradpre = make_real3(0.0,0.0,0.0);
    real3 gradS   = make_real3(0.0,0.0,0.0);
    real  delphi  = 0.0;

    for (size_t k=1;k<lbmaux[0].Nneigh;k++)
    {
        // Periodic wrap, single conditional adjustment per axis instead of an
        // integer modulo by a run-time divisor (see cudaFusedStreamMacro).
        int inx = (int)icx + (int)lbmaux[0].C[k].x;
        int iny = (int)icy + (int)lbmaux[0].C[k].y;
        int inz = (int)icz + (int)lbmaux[0].C[k].z;
        if (inx<0) inx += (int)lbmaux[0].Nx; else if (inx>=(int)lbmaux[0].Nx) inx -= (int)lbmaux[0].Nx;
        if (iny<0) iny += (int)lbmaux[0].Ny; else if (iny>=(int)lbmaux[0].Ny) iny -= (int)lbmaux[0].Ny;
        if (inz<0) inz += (int)lbmaux[0].Nz; else if (inz>=(int)lbmaux[0].Nz) inz -= (int)lbmaux[0].Nz;
        size_t in  = inx + iny*lbmaux[0].Nx + inz*lbmaux[0].Nx*lbmaux[0].Ny;

        real pren = Rho[in];
        real phin = Rho[in+1*lbmaux[0].Ncells];
        real fln  = Vel[in+2*lbmaux[0].Ncells].x;
        real fsn  = 1.0-fln;
        real rhon = phin*(fsn*lbmaux[0].rho[0] + fln*lbmaux[0].rho[1])+fln*(1.0-phin)*lbmaux[0].rho[2];
        real Sn   = Vel[in+2*lbmaux[0].Ncells].z;
        
        gradpre  = gradpre + lbmaux[0].W[k]*pren*lbmaux[0].C[k];
        gradphi  = gradphi + lbmaux[0].W[k]*phin*lbmaux[0].C[k];
        gradrho  = gradrho + lbmaux[0].W[k]*rhon*lbmaux[0].C[k];
        gradS    = gradS   + lbmaux[0].W[k]*Sn  *lbmaux[0].C[k];
        delphi  +=       2.0*lbmaux[0].W[k]*(phin-phi);
    }
    gradphi = (3.0/lbmaux[0].dx)*gradphi;
    gradrho = (3.0/lbmaux[0].dx)*gradrho;
    gradpre = (3.0/lbmaux[0].dx)*gradpre;
    gradS   = (3.0/lbmaux[0].dx)*gradS  ;
    delphi *= 3.0/(lbmaux[0].dx*lbmaux[0].dx);

    real3 n    = (1.0/norm(gradphi))*gradphi;
    if (norm(gradphi)<1.0e-12) n = make_real3(0.0,0.0,0.0);
    real  divu = (1.0-lbmaux[0].rho[0]/lbmaux[0].rho[1])*dfdt;
    
    real  tau   = lbmaux[0].Tau[0];
    // tau is fixed for this cell, so a single reciprocal replaces the Nneigh
    // divisions below (`x/tau` -> `x*itau`; each quotient may move <=1 ulp).
    const real itau = 1.0/tau;
    real  taup  = lbmaux[0].Tau[1];
    real  kappa = phi*(fs*lbmaux[0].kap[0] + fl*lbmaux[0].kap[1])+fl*(1.0-phi)*lbmaux[0].kap[2];
    real  tauh  = 3.0*kappa*lbmaux[0].dt/(lbmaux[0].dx*lbmaux[0].dx) + 0.5;
    real  VdotV                      = dotreal3(vel,vel);
    real  mu                         = 4.0*b*(phi)*(phi-1.0)*(phi-0.5) - a*delphi;
    BForce[ic]                       = BForce[ic] + mu*gradphi;
    real3 Fm                         = BForce[ic] + Cs*Cs*gradrho/3.0 + Cs*Cs*gradS/3.0 - gradpre;
    BForce[ic + 1*lbmaux[0].Ncells]  = -rho*fs*(BForce[ic + 1*lbmaux[0].Ncells])/lbmaux[0].dt;
    real  VdotF = dotreal3(vel,Fm);
    for (size_t k=0;k<lbmaux[0].Nneigh;k++)
    {
        real VdotC = dotreal3(vel,lbmaux[0].C[k]);
        real FdotC = dotreal3(Fm ,lbmaux[0].C[k]);
        //Navier Stokes equation
        real sk    = 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs);
        real Feq   = lbmaux[0].W[k]*(3.0*pre/(Cs*Cs) + rho*sk);
        real Fk    = lbmaux[0].W[k]*(S + 3.0*dotreal3(lbmaux[0].C[k],BForce[ic] + BForce[ic + 1*lbmaux[0].Ncells])/Cs + 4.5*VdotC*FdotC/(Cs*Cs) - 1.5*VdotF/(Cs*Cs));
        if (k==0)  
        {
            Feq    += -3.0*pre/(Cs*Cs);
            BForce[ic + 2*lbmaux[0].Ncells].x = 0.5*lbmaux[0].dt*S + tau*lbmaux[0].dt*Fk + rho*lbmaux[0].W[k]*sk;
        }
        size_t idx = FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic);
        Ftemp[idx] = F[idx] - (F[idx]-Feq)*itau + (1.0-0.5*itau)*lbmaux[0].dt*Fk;
        if (IsSolid[ic]) Ftemp[idx] = F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,lbmaux[0].Op[k],ic)]; 

        //Phase field equation
        idx  = FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,1,k,ic);
        Feq   = lbmaux[0].W[k]*phi*(1.0 + 3.0*VdotC/Cs);
        real G     = 3.0*lbmaux[0].W[k]*dotreal3(lbmaux[0].C[k],dFdt+Cs*Cs/3.0*lambda*n)/(Cs*Cs)
                     + lbmaux[0].W[k]*phi*divu;
        if (k==0) BForce[ic + 2*lbmaux[0].Ncells].y = 0.5*lbmaux[0].dt*phi*divu;
        Ftemp[idx] = F[idx] - (F[idx]-Feq)/taup + (1.0-0.5/taup)*lbmaux[0].dt*G;

        // Enthalpy equation
        idx   = FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,2,k,ic);
        Feq   = lbmaux[0].W[k]*Cp*Temp*(1.0 + sk);
        if (k==0)  Feq += H - Cp*Temp;
        Ftemp[idx] = F[idx] - (F[idx]-Feq)/tauh;
    }


    //update for next time step. Care must be taken if vel is not zero at the beginning
    Vel   [ic+1*lbmaux[0].Ncells]   = phi*vel;
    BForce[ic+2*lbmaux[0].Ncells].z = rho*divu + dotreal3(vel,gradrho);
}

__global__ void cudaCollidePF(bool const * IsSolid, real * F, real * Ftemp, real3 * BForce, real3 * Vel, real * Rho, lbm_aux const * lbmaux)
{
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Ncells) return;

    real Cs    = lbmaux[0].Cs;
    size_t icx = ic%lbmaux[0].Nx;
    size_t icy = (ic/lbmaux[0].Nx)%lbmaux[0].Ny;
    size_t icz = (ic/(lbmaux[0].Nx*lbmaux[0].Ny))%lbmaux[0].Nz;

    //Phase field variables
    real3 vel   = Vel[ic]; // it is ic since only the velocity of the first layer is relavant
    real  phi   = Rho[ic+1*lbmaux[0].Ncells];
    real3 dFdt  = (phi*vel - Vel[ic+1*lbmaux[0].Ncells])/lbmaux[0].dt; //Here we will use the Vel of lattice one as a temporal variable for the
                                                                       //phase field flux
    real lambda = 4.0*phi*(1.0-phi)/lbmaux[0].thick;
    real a      = 1.5*lbmaux[0].sigma*lbmaux[0].thick;
    real b      = 12.0*lbmaux[0].sigma/lbmaux[0].thick;


    //Density variables
    real rho  = phi*lbmaux[0].rho[0] + (1.0-phi)*lbmaux[0].rho[1];
    real pre  = Rho[ic];
    real S    = BForce[ic+1*lbmaux[0].Ncells].x;
    
    //Gradients
    real3 gradphi = make_real3(0.0,0.0,0.0);
    real3 gradrho = make_real3(0.0,0.0,0.0);
    real3 gradpre = make_real3(0.0,0.0,0.0);
    real3 gradS   = make_real3(0.0,0.0,0.0);
    real  delphi  = 0.0;

    for (size_t k=1;k<lbmaux[0].Nneigh;k++)
    {
        // Periodic wrap, single conditional adjustment per axis instead of an
        // integer modulo by a run-time divisor (see cudaFusedStreamMacro).
        int inx = (int)icx + (int)lbmaux[0].C[k].x;
        int iny = (int)icy + (int)lbmaux[0].C[k].y;
        int inz = (int)icz + (int)lbmaux[0].C[k].z;
        if (inx<0) inx += (int)lbmaux[0].Nx; else if (inx>=(int)lbmaux[0].Nx) inx -= (int)lbmaux[0].Nx;
        if (iny<0) iny += (int)lbmaux[0].Ny; else if (iny>=(int)lbmaux[0].Ny) iny -= (int)lbmaux[0].Ny;
        if (inz<0) inz += (int)lbmaux[0].Nz; else if (inz>=(int)lbmaux[0].Nz) inz -= (int)lbmaux[0].Nz;
        size_t in  = inx + iny*lbmaux[0].Nx + inz*lbmaux[0].Nx*lbmaux[0].Ny;

        real pren = Rho[in];
        real phin = Rho[in+1*lbmaux[0].Ncells];
        real rhon = phin*lbmaux[0].rho[0]+(1.0-phin)*lbmaux[0].rho[1];
        real Sn   = BForce[in+1*lbmaux[0].Ncells].x;
        
        gradpre  = gradpre + lbmaux[0].W[k]*pren*lbmaux[0].C[k];
        gradphi  = gradphi + lbmaux[0].W[k]*phin*lbmaux[0].C[k];
        gradrho  = gradrho + lbmaux[0].W[k]*rhon*lbmaux[0].C[k];
        gradS    = gradS   + lbmaux[0].W[k]*Sn  *lbmaux[0].C[k];
        delphi  +=       2.0*lbmaux[0].W[k]*(phin-phi);
    }
    gradphi = (3.0/lbmaux[0].dx)*gradphi;
    gradrho = (3.0/lbmaux[0].dx)*gradrho;
    gradpre = (3.0/lbmaux[0].dx)*gradpre;
    gradS   = (3.0/lbmaux[0].dx)*gradS  ;
    delphi *= 3.0/(lbmaux[0].dx*lbmaux[0].dx);

    real3 n    = (1.0/norm(gradphi))*gradphi;
    if (norm(gradphi)<1.0e-12) n = make_real3(0.0,0.0,0.0);
    
    real  tau   = lbmaux[0].Tau[0];
    // tau is fixed for this cell, so a single reciprocal replaces the Nneigh
    // divisions below (`x/tau` -> `x*itau`; each quotient may move <=1 ulp).
    const real itau = 1.0/tau;
    real  taup  = lbmaux[0].Tau[1];
    real  VdotV                      = dotreal3(vel,vel);
    real  mu                         = 4.0*b*(phi)*(phi-1.0)*(phi-0.5) - a*delphi;
    BForce[ic]                       = BForce[ic] + mu*gradphi;
    real3 Fm                         = BForce[ic] + Cs*Cs*gradrho/3.0 + Cs*Cs*gradS/3.0 - gradpre;
    real  VdotF = dotreal3(vel,Fm);
    for (size_t k=0;k<lbmaux[0].Nneigh;k++)
    {
        real VdotC = dotreal3(vel,lbmaux[0].C[k]);
        real FdotC = dotreal3(Fm ,lbmaux[0].C[k]);
        //Navier Stokes equation
        real sk    = 3.0*VdotC/Cs + 4.5*VdotC*VdotC/(Cs*Cs) - 1.5*VdotV/(Cs*Cs);
        real Feq   = lbmaux[0].W[k]*(3.0*pre/(Cs*Cs) + rho*sk);
        real Fk    = lbmaux[0].W[k]*(S + 3.0*dotreal3(lbmaux[0].C[k],BForce[ic])/Cs + 4.5*VdotC*FdotC/(Cs*Cs) - 1.5*VdotF/(Cs*Cs));
        if (k==0)  
        {
            Feq    += -3.0*pre/(Cs*Cs);
            BForce[ic + 1*lbmaux[0].Ncells].z = 0.5*lbmaux[0].dt*S + tau*lbmaux[0].dt*Fk + rho*lbmaux[0].W[k]*sk;
        }
        size_t idx = FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic);
        Ftemp[idx] = F[idx] - (F[idx]-Feq)*itau + (1.0-0.5*itau)*lbmaux[0].dt*Fk;
        if (IsSolid[ic]) Ftemp[idx] = F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,lbmaux[0].Op[k],ic)]; 

        //Phase field equation
        idx  = FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,1,k,ic);
        Feq   = lbmaux[0].W[k]*phi*(1.0 + 3.0*VdotC/Cs);
        real G     = 3.0*lbmaux[0].W[k]*dotreal3(lbmaux[0].C[k],dFdt+Cs*Cs/3.0*lambda*n)/(Cs*Cs);
        Ftemp[idx] = F[idx] - (F[idx]-Feq)/taup + (1.0-0.5/taup)*lbmaux[0].dt*G;
    }


    //update for next time step
    Vel   [ic+1*lbmaux[0].Ncells]   = phi*vel;
    BForce[ic+1*lbmaux[0].Ncells].y = dotreal3(vel,gradrho);
}

__global__ void cudaCollideSW(real * F, real * Ftemp, real3 * BForce, real3 * Vel, real * Rho, lbm_aux const * lbmaux)
{   
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Nl*lbmaux[0].Ncells) return;

    const size_t Ncells = lbmaux[0].Ncells;
    const size_t Nn     = lbmaux[0].Nneigh;
    const size_t icl    = ic/Ncells;
    const size_t ic0    = ic - icl*Ncells;

    real3 vel   = Vel[ic];
    real  h     = Rho[ic];
    real  tau   = lbmaux[0].Tau[0];
    
    real  NonEq[27];
    real  Q = 0.0;
    for (size_t k=0;k<lbmaux[0].Nneigh;k++)
    {
        NonEq[k]     = F[FIDX(Ncells,Nn,icl,k,ic0)] - FeqSW(k,h,vel,lbmaux);
        Q           += NonEq[k]*NonEq[k]*lbmaux[0].EEk[k];
    }
    Q = sqrt(Q);
    tau = 0.5*(tau+sqrt(tau*tau + 6.0*Q*lbmaux[0].Sc*lbmaux[0].Sc/h));
    // tau is fixed for this cell, so a single reciprocal replaces the
    // Nneigh divisions below.
    const real itau = 1.0/tau;

    real3 Force = -lbmaux[0].g*h*BForce[ic] - lbmaux[0].cap[0]*norm(vel)*vel;

    bool valid = true;
    real alpha = 1.0;
    size_t numit = 0;
    while (valid&&numit<2)
    {
        valid = false;
        for (size_t k=0;k<lbmaux[0].Nneigh;k++)
        {
            Ftemp[FIDX(Ncells,Nn,icl,k,ic0)] = F[FIDX(Ncells,Nn,icl,k,ic0)] - alpha*(NonEq[k]*itau -
                    lbmaux[0].dt*dotreal3(lbmaux[0].C[k],Force)/(6.0*lbmaux[0].Cs));
            if (Ftemp[FIDX(Ncells,Nn,icl,k,ic0)]<0.0)
            {
                real temp = tau*F[FIDX(Ncells,Nn,icl,k,ic0)]/(NonEq[k] - lbmaux[0].dt*dotreal3(lbmaux[0].C[k],Force)/(6.0*lbmaux[0].Cs));
                if (temp<alpha) alpha = temp;
                valid = true;
            }
        }
        if (valid) numit++;
    }
}

__global__ void cudaApplyForcesSC(uint3 * pCellPairs, bool const * IsSolid, real3 * BForce, real const * Rho, lbm_aux const * lbmaux)
{
    size_t icp = threadIdx.x + blockIdx.x * blockDim.x;
    if (icp>=lbmaux[0].NCPairs) return;
    size_t ic = pCellPairs[icp].x;
    size_t in = pCellPairs[icp].y;
    size_t k  = pCellPairs[icp].z;

    for (size_t il=0;il<lbmaux[0].Nl;il++)
    {
        real psic = 1.0;
        real psin = 1.0;
        real G    = lbmaux[0].G[il];
        if (fabs(G)<1.0e-12) continue;
        if (!IsSolid[ic]) psic = lbmaux[0].Psi[il]*exp(-lbmaux[0].Rhoref[il]/Rho[ic+il*lbmaux[0].Ncells]);
        else              G    = lbmaux[0].Gs[il];
        if (!IsSolid[in]) psin = lbmaux[0].Psi[il]*exp(-lbmaux[0].Rhoref[il]/Rho[in+il*lbmaux[0].Ncells]);
        else              G    = lbmaux[0].Gs[il];
        
        real3 bforce = (-G*lbmaux[0].W[k]*psic*psin)*lbmaux[0].C[k];

        atomicAdd(&BForce[ic+il*lbmaux[0].Ncells].x, bforce.x);
        atomicAdd(&BForce[ic+il*lbmaux[0].Ncells].y, bforce.y);
        atomicAdd(&BForce[ic+il*lbmaux[0].Ncells].z, bforce.z);
        atomicAdd(&BForce[in+il*lbmaux[0].Ncells].x,-bforce.x);
        atomicAdd(&BForce[in+il*lbmaux[0].Ncells].y,-bforce.y);
        atomicAdd(&BForce[in+il*lbmaux[0].Ncells].z,-bforce.z);
    }

    //printf("BForce %d %f %f %f \n",ic,BForce[ic].x,BForce[ic].y,BForce[ic].z);
}

__global__ void cudaApplyForcesSCMP(uint3 * pCellPairs, bool const * IsSolid, real3 * BForce, real const * Rho, lbm_aux const * lbmaux)
{
    size_t icp = threadIdx.x + blockIdx.x * blockDim.x;
    if (icp>=lbmaux[0].NCPairs) return;
    size_t ic = pCellPairs[icp].x;
    size_t in = pCellPairs[icp].y;
    size_t k  = pCellPairs[icp].z;

    for (size_t il=0;il<lbmaux[0].Nl;il++)
    {
        real psic = 0.0;
        real psin = 0.0;
        real G    = lbmaux[0].G[il];
        if (fabs(G)<1.0e-12) continue;
        if (!IsSolid[ic+il*lbmaux[0].Ncells]) psic = lbmaux[0].Psi[il]*exp(-lbmaux[0].Rhoref[il]/Rho[ic+il*lbmaux[0].Ncells]);
        else              G    = lbmaux[0].Gs[il];
        if (!IsSolid[in+il*lbmaux[0].Ncells]) psin = lbmaux[0].Psi[il]*exp(-lbmaux[0].Rhoref[il]/Rho[in+il*lbmaux[0].Ncells]);
        else              G    = lbmaux[0].Gs[il];

        real3 bforce = (-G*lbmaux[0].W[k]*psic*psin)*lbmaux[0].C[k];

        atomicAdd(&BForce[ic+il*lbmaux[0].Ncells].x, bforce.x);
        atomicAdd(&BForce[ic+il*lbmaux[0].Ncells].y, bforce.y);
        atomicAdd(&BForce[ic+il*lbmaux[0].Ncells].z, bforce.z);
        atomicAdd(&BForce[in+il*lbmaux[0].Ncells].x,-bforce.x);
        atomicAdd(&BForce[in+il*lbmaux[0].Ncells].y,-bforce.y);
        atomicAdd(&BForce[in+il*lbmaux[0].Ncells].z,-bforce.z);
    }
    
    for (size_t il1=0    ;il1<lbmaux[0].Nl-1;il1++)
    for (size_t il2=il1+1;il2<lbmaux[0].Nl  ;il2++)
    {
        real psic = 1.0;
        real psin = 1.0;
        real G    = lbmaux[0].Gmix;
        if (!IsSolid[ic+il1*lbmaux[0].Ncells]) psic = Rho[ic+il1*lbmaux[0].Ncells];
        else              G    = lbmaux[0].Gs[il2];
        if (!IsSolid[in+il2*lbmaux[0].Ncells]) psin = Rho[in+il2*lbmaux[0].Ncells];
        else              G    = lbmaux[0].Gs[il1];

        real3 bforce = (-G*lbmaux[0].W[k]*psic*psin)*lbmaux[0].C[k];

        atomicAdd(&BForce[ic+il1*lbmaux[0].Ncells].x, bforce.x);
        atomicAdd(&BForce[ic+il1*lbmaux[0].Ncells].y, bforce.y);
        atomicAdd(&BForce[ic+il1*lbmaux[0].Ncells].z, bforce.z);
        atomicAdd(&BForce[in+il2*lbmaux[0].Ncells].x,-bforce.x);
        atomicAdd(&BForce[in+il2*lbmaux[0].Ncells].y,-bforce.y);
        atomicAdd(&BForce[in+il2*lbmaux[0].Ncells].z,-bforce.z);

        psic = 1.0;
        psin = 1.0;
        G    = lbmaux[0].Gmix;
        if (!IsSolid[ic+il2*lbmaux[0].Ncells]) psic = Rho[ic+il2*lbmaux[0].Ncells];
        else              G    = lbmaux[0].Gs[il1];
        if (!IsSolid[in+il1*lbmaux[0].Ncells]) psin = Rho[in+il1*lbmaux[0].Ncells];
        else              G    = lbmaux[0].Gs[il2];

        bforce = (-G*lbmaux[0].W[k]*psic*psin)*lbmaux[0].C[k];

        atomicAdd(&BForce[ic+il2*lbmaux[0].Ncells].x, bforce.x);
        atomicAdd(&BForce[ic+il2*lbmaux[0].Ncells].y, bforce.y);
        atomicAdd(&BForce[ic+il2*lbmaux[0].Ncells].z, bforce.z);
        atomicAdd(&BForce[in+il1*lbmaux[0].Ncells].x,-bforce.x);
        atomicAdd(&BForce[in+il1*lbmaux[0].Ncells].y,-bforce.y);
        atomicAdd(&BForce[in+il1*lbmaux[0].Ncells].z,-bforce.z);
    }
    
}

__global__ void cudaStream1(real * F, real * Ftemp, real3 * BForce, lbm_aux * lbmaux)
{
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Nl*lbmaux[0].Ncells) return;

    size_t icx = ic%lbmaux[0].Nx;
    size_t icy = (ic/lbmaux[0].Nx)%lbmaux[0].Ny;
    size_t icz = (ic/(lbmaux[0].Nx*lbmaux[0].Ny))%lbmaux[0].Nz;
    size_t icl = ic/lbmaux[0].Ncells;
    size_t ic0 = ic - icl*lbmaux[0].Ncells;

    for (size_t k=0;k<lbmaux[0].Nneigh;k++)
    {
        // Periodic wrap, single conditional adjustment per axis instead of an
        // integer modulo by a run-time divisor (see cudaFusedStreamMacro).
        int inx = (int)icx + (int)lbmaux[0].C[k].x;
        int iny = (int)icy + (int)lbmaux[0].C[k].y;
        int inz = (int)icz + (int)lbmaux[0].C[k].z;
        if (inx<0) inx += (int)lbmaux[0].Nx; else if (inx>=(int)lbmaux[0].Nx) inx -= (int)lbmaux[0].Nx;
        if (iny<0) iny += (int)lbmaux[0].Ny; else if (iny>=(int)lbmaux[0].Ny) iny -= (int)lbmaux[0].Ny;
        if (inz<0) inz += (int)lbmaux[0].Nz; else if (inz>=(int)lbmaux[0].Nz) inz -= (int)lbmaux[0].Nz;
        size_t in0 = (size_t)inx + (size_t)iny*lbmaux[0].Nx + (size_t)inz*lbmaux[0].Nx*lbmaux[0].Ny;
        Ftemp[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,in0)] = F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,ic0)];
        //if (ic==lbmaux[0].Ncells/2+lbmaux[0].Nx/2-1) printf("%g %lu %lu \n",F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,in0)],in0,k);
    }
}

__global__ void cudaStream2(bool const * IsSolid, real * F, real * Ftemp, real3 * BForce, real3 * Vel, real * Rho, lbm_aux * lbmaux)
{
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Nl*lbmaux[0].Ncells) return;
    const size_t icl = ic/lbmaux[0].Ncells;
    const size_t ic0 = ic - icl*lbmaux[0].Ncells;
    BForce[ic] = make_real3(0.0,0.0,0.0);
    //for (size_t k=0;k<lbmaux[0].Nneigh;k++)
    //{
        //F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,ic0)] = Ftemp[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,ic0)];
    //}
    Rho   [ic] = 0.0;
    Vel   [ic] = make_real3(0.0,0.0,0.0);
    if (!IsSolid[ic])
    {
        for (size_t k=0;k<lbmaux[0].Nneigh;k++)
        {
            Rho[ic] += F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,ic0)];
            Vel[ic] = Vel[ic] + F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,ic0)]*lbmaux[0].C[k];
            //if (ic==0) printf("k: %lu %f %f %f %f \n",k,Rho[ic],Vel[ic].x,Vel[ic].y,Vel[ic].z);
        }
        Vel[ic] = lbmaux[0].Cs/Rho[ic]*Vel[ic];
    }
}

__global__ void cudaStreamPF2(bool const * IsSolid, real * F, real * Ftemp, real3 * BForce, real3 * Vel, real * Rho, lbm_aux * lbmaux)
{
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Ncells) return;
    Rho   [ic                   ] = BForce[ic+1*lbmaux[0].Ncells].z;
    Rho   [ic+1*lbmaux[0].Ncells] = 0.0;
    Vel   [ic] = make_real3(0.0,0.0,0.0);
    for (size_t k=0;k<lbmaux[0].Nneigh;k++)
    {
        if (k!=0) Rho[ic                     ] += F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic)];
                  Rho[ic + 1*lbmaux[0].Ncells] += F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,1,k,ic)];
        
        //if (ic==217*lbmaux[0].Nx+0) printf("%g %g %g %lu \n",F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic)],Ftemp[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic)],Rho[ic+0*lbmaux[0].Ncells],k);
        Vel[ic] = Vel[ic] + F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic)]*lbmaux[0].C[k];
    }
    Rho[ic] *= lbmaux[0].Cs*lbmaux[0].Cs/3.0/(1.0-lbmaux[0].W[0]);


    real phi  = Rho[ic + 1*lbmaux[0].Ncells];
    real rho  = phi*lbmaux[0].rho[0] + (1.0-phi)*lbmaux[0].rho[1];
    Vel[ic]   = (lbmaux[0].Cs/rho)*(Vel[ic]+0.5*lbmaux[0].dt*BForce[ic]);

    BForce[ic+1*lbmaux[0].Ncells].x = BForce[ic+1*lbmaux[0].Ncells].y;
    BForce[ic] = make_real3(0.0,0.0,0.0);
}

__global__ void cudaStreamPFI2(bool const * IsSolid, real * F, real * Ftemp, real3 * BForce, real3 * Vel, real * Rho, lbm_aux * lbmaux)
{
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Ncells) return;
    Rho   [ic                   ] = BForce[ic+2*lbmaux[0].Ncells].x;
    Rho   [ic+1*lbmaux[0].Ncells] = BForce[ic+2*lbmaux[0].Ncells].y;
    Rho   [ic+2*lbmaux[0].Ncells] = 0.0;
    Vel   [ic] = make_real3(0.0,0.0,0.0);
    //if (ic==lbmaux[0].Ncells/2+lbmaux[0].Nx/2) printf("%g %g %g %lu \n",Rho[ic],Rho[ic+1*lbmaux[0].Ncells],Rho[ic+2*lbmaux[0].Ncells],lbmaux[0].iter);
    for (size_t k=0;k<lbmaux[0].Nneigh;k++)
    {
        if (k!=0) Rho[ic                     ] += F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic)];
                  Rho[ic + 1*lbmaux[0].Ncells] += F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,1,k,ic)];
                  Rho[ic + 2*lbmaux[0].Ncells] += F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,2,k,ic)];
        
        //if (ic==217*lbmaux[0].Nx+0) printf("%g %g %g %lu \n",F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic)],Ftemp[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic)],Rho[ic+0*lbmaux[0].Ncells],k);
        Vel[ic] = Vel[ic] + F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ic)]*lbmaux[0].C[k];
    }

    Rho[ic] *= lbmaux[0].Cs*lbmaux[0].Cs/3.0/(1.0-lbmaux[0].W[0]);

    //if (ic==216*lbmaux[0].Nx+199) printf("%g %g %g %lu \n",Rho[ic],Rho[ic+1*lbmaux[0].Ncells],Rho[ic+2*lbmaux[0].Ncells],lbmaux[0].iter);

    real H    = Rho[ic + 2*lbmaux[0].Ncells];
    real Hs   = lbmaux[0].Ts*lbmaux[0].cap[0];
    real Hl   = lbmaux[0].Tl*lbmaux[0].cap[1]+lbmaux[0].L;
    real fl   = 0.0;
    if      (H>=Hs&&H<=Hl) fl = (H-Hs)/(Hl-Hs);
    else if (H>Hl)         fl = 1.0;
    Vel[ic + 2*lbmaux[0].Ncells].y = Vel[ic + 2*lbmaux[0].Ncells].x;
    Vel[ic + 2*lbmaux[0].Ncells].x = fl;
    real fs = 1.0 - fl;

    real phi  = Rho[ic + 1*lbmaux[0].Ncells];
    real rho  = phi*(fs*lbmaux[0].rho[0] + fl*lbmaux[0].rho[1])+fl*(1.0-phi)*lbmaux[0].rho[2];
    BForce[ic + 1*lbmaux[0].Ncells] = (lbmaux[0].Cs/rho)*(Vel[ic] + 0.5*lbmaux[0].dt*BForce[ic]);
    Vel[ic] = (1.0-0.5*fs)*BForce[ic + 1*lbmaux[0].Ncells];

    Vel[ic+2*lbmaux[0].Ncells].z = BForce[ic+2*lbmaux[0].Ncells].z;
    BForce[ic] = make_real3(0.0,0.0,0.0);
}

__global__ void cudaStreamSW2(bool const * IsSolid, real * F, real * Ftemp, real3 * BForce, real3 * Vel, real * Rho, lbm_aux * lbmaux)
{
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Nl*lbmaux[0].Ncells) return;
    const size_t icl = ic/lbmaux[0].Ncells;
    const size_t ic0 = ic - icl*lbmaux[0].Ncells;
    //BForce[ic] = make_real3(0.0,0.0,0.0);
    //for (size_t k=0;k<lbmaux[0].Nneigh;k++)
    //{
        //F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,ic0)] = Ftemp[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,ic0)];
    //}
    Rho   [ic] = 0.0;
    Vel   [ic] = make_real3(0.0,0.0,0.0);
    if (!IsSolid[ic])
    {
        for (size_t k=0;k<lbmaux[0].Nneigh;k++)
        {
            Rho[ic] += F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,ic0)];
            Vel[ic] = Vel[ic] + F[FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,icl,k,ic0)]*lbmaux[0].C[k];
            //if (ic==0) printf("k: %lu %f %f %f %f \n",k,Rho[ic],Vel[ic].x,Vel[ic].y,Vel[ic].z);
        }
        Vel[ic] = lbmaux[0].Cs/Rho[ic]*Vel[ic];
    }
}
// cudaCollideMP_MRTD2Q9<NN>
//
// Multicomponent multiple-relaxation-time collision (D2Q9), the CUDA mirror of
// Domain::CollideMP_MRTD2Q9.  The shared per-cell arithmetic lives in
// above in this file, so this kernel and the CPU loop evaluate the same
// expressions; what is added here is the data layout, the neighbour wrap and
// the two optional model source terms.
//
// The velocity of the equilibrium is the mass weighted average over the layers
// at the same cell, (sum_il rho_il u_il)/(sum_il rho_il), which is what the
// multicomponent pseudopotential MRT model of the reference study uses; with
// `velshift` it also carries the dt F/(2 rho) half step of that scheme.
//
// MRTSrc and MRTFrc are the two optional moment space sources of the caller,
// both moment major: k*Nl*Ncells + il*Ncells + ic (this is NOT the population
// order, which is (il*Nneigh+k)*Ncells+ic).  MRTFrc joins the Guo source inside
// the (I - S/2) factor, MRTSrc is integrated outside it; each is NULL when the
// caller has nothing to add.  The kernel therefore carries no equation of state
// and no model coefficient: every Shan-Chen specific term is the caller's
// business (the model fills MRTFrc/MRTSrc in its own force pass).
template <size_t NN>
__global__ void cudaCollideMP_MRTD2Q9
(
    bool   const * __restrict__ IsSolid,
    real         * __restrict__ F,
    real         * __restrict__ Ftemp,
    real3  const * __restrict__ BForce,
    real3  const * __restrict__ Vel,
    real   const * __restrict__ Rho,
    real   const * __restrict__ MRTSrc,
    real   const * __restrict__ MRTFrc,
    real   const s_rho, real const s_e, real const s_sai,
    real   const s_j,   real const s_q,
    bool   const velshift,
    lbm_aux const * __restrict__ lbmaux
)
{
    const size_t Nneigh = (NN>0) ? NN : lbmaux[0].Nneigh;
    if (Nneigh!=9) return;   // the moment matrix above is D2Q9 only
    const size_t Ncells = lbmaux[0].Ncells;
    const size_t Nl     = lbmaux[0].Nl;
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=Ncells) return;

    const real Cs   = lbmaux[0].Cs;
    const real dt   = lbmaux[0].dt;
    const real iCs  = 1.0/Cs;

    // Shared velocity: mass weighted average over the layers of this cell.  The
    // stored Vel carries the Cs factor of the streaming pass (Vel = Cs u).
    // velshift adds the dt F/(2 rho) of the reference scheme per layer, which
    // becomes dt Fs/2 on the mass weighted average (Domain::MRTVelShift).
    real3 vs = make_real3(0.0,0.0,0.0);
    real3 Fs = make_real3(0.0,0.0,0.0);
    real  den = 0.0;
    for (size_t il=0;il<Nl;il++)
    {
        vs  = vs  + Rho[ic+il*Ncells]*Vel[ic+il*Ncells];
        den = den + Rho[ic+il*Ncells];
        if (velshift) Fs = Fs + BForce[ic+il*Ncells];
    }
    real3 veff = make_real3(0.0,0.0,0.0);
    if (den>0.0)
    {
        real const k = iCs/den;
        real const h = (velshift) ? 0.5*dt*Cs : 0.0;
        veff = make_real3((vs.x+h*Fs.x)*k,(vs.y+h*Fs.y)*k,(vs.z+h*Fs.z)*k);
    }

    for (size_t il=0;il<Nl;il++)
    {
        size_t const c = ic+il*Ncells;
        if (IsSolid[c])
        {
            #pragma unroll
            for (size_t k=0;k<9;k++) Ftemp[FIDX(Ncells,Nneigh,il,k,ic)] = F[FIDX(Ncells,Nneigh,il,lbmaux[0].Op[k],ic)];
            continue;
        }

        const real rho = Rho[c];
        const real3 FF = BForce[c];
        const real s_v = 1.0/lbmaux[0].Tau[il];

        real f[9];
        #pragma unroll
        for (size_t k=0;k<9;k++) f[k] = F[FIDX(Ncells,Nneigh,il,k,ic)];

        // The caller's extra moment space source, laid out like F: moment k,
        // layer il, cell ic.  NULL means the plain MRT collide.
        double srcd[9], frcd[9];
        #pragma unroll
        for (size_t k=0;k<9;k++) srcd[k] = (MRTSrc!=NULL)  ? (double)MRTSrc [k*Nl*Ncells+c] : 0.0;
        #pragma unroll
        for (size_t k=0;k<9;k++) frcd[k] = (MRTFrc!=NULL) ? (double)MRTFrc[k*Nl*Ncells+c] : 0.0;

        double fd[9], fnd[9];
        #pragma unroll
        for (size_t k=0;k<9;k++) fd[k] = f[k];
        MRTCollideD2Q9(fd,rho,veff.x,veff.y,FF.x,FF.y,dt,s_rho,s_e,s_sai,s_j,s_q,s_v,frcd,srcd,fnd,lbmaux[0].PosLim);
        #pragma unroll
        for (size_t k=0;k<9;k++) Ftemp[FIDX(Ncells,Nneigh,il,k,ic)] = f[k]-(real)fnd[k];
    }
}

// D3Q15 mirror of cudaCollideMP_MRTD2Q9: the same hand-over convention (only
// Ftemp is filled, Solve owns the swap), the same mass weighted shared velocity
// (sum_il rho_il u_il)/(sum_il rho_il), the same bounce-back on solid cells,
// and the per cell arithmetic is FLBM::MRTCollideD3Q15, which the CPU
// CollideMP_MRTD3Q15 calls as well.  Like the D2Q9 kernel it knows no model:
// the optional moment space source arrives through MRTSrc, and the D3Q15
// collide has no built-in model term of its own.
template <size_t NN>
__global__ void cudaCollideMP_MRTD3Q15
(
    bool   const * __restrict__ IsSolid,
    real         * __restrict__ F,
    real         * __restrict__ Ftemp,
    real3  const * __restrict__ BForce,
    real3  const * __restrict__ Vel,
    real   const * __restrict__ Rho,
    real   const * __restrict__ MRTSrc,
    real   const * __restrict__ MRTFrc,
    real   const s_rho, real const s_e, real const s_sai,
    real   const s_j,   real const s_q, real const s_pi,
    bool   const velshift,
    lbm_aux const * __restrict__ lbmaux
)
{
    const size_t Nneigh = (NN>0) ? NN : lbmaux[0].Nneigh;
    if (Nneigh!=15) return;   // the moment matrix here is D3Q15 only
    const size_t Ncells = lbmaux[0].Ncells;
    const size_t Nl     = lbmaux[0].Nl;
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=Ncells) return;

    const real Cs  = lbmaux[0].Cs;
    const real dt  = lbmaux[0].dt;
    const real iCs = 1.0/Cs;

    real3 vs  = make_real3(0.0,0.0,0.0);
    real3 Fs  = make_real3(0.0,0.0,0.0);
    real  den = 0.0;
    for (size_t il=0;il<Nl;il++)
    {
        vs  = vs  + Rho[ic+il*Ncells]*Vel[ic+il*Ncells];
        den = den + Rho[ic+il*Ncells];
        if (velshift) Fs = Fs + BForce[ic+il*Ncells];
    }
    real3 veff = make_real3(0.0,0.0,0.0);
    if (den>0.0)
    {
        real const k = iCs/den;
        real const h = (velshift) ? 0.5*dt*Cs : 0.0;
        veff = make_real3((vs.x+h*Fs.x)*k,(vs.y+h*Fs.y)*k,(vs.z+h*Fs.z)*k);
    }

    for (size_t il=0;il<Nl;il++)
    {
        size_t const c = ic+il*Ncells;
        if (IsSolid[c])
        {
            #pragma unroll
            for (size_t k=0;k<15;k++) Ftemp[FIDX(Ncells,Nneigh,il,k,ic)] = F[FIDX(Ncells,Nneigh,il,lbmaux[0].Op[k],ic)];
            continue;
        }

        real const rho = Rho[c];
        real3 const FF = BForce[c];
        real const s_v = 1.0/lbmaux[0].Tau[il];

        // The caller's extra moment space source, laid out like F: moment k,
        // layer il, cell ic.  NULL means the plain MRT collide.
        double srcd[15], frcd[15];
        #pragma unroll
        for (size_t k=0;k<15;k++) srcd[k] = (MRTSrc!=NULL)  ? (double)MRTSrc [k*Nl*Ncells+c] : 0.0;
        #pragma unroll
        for (size_t k=0;k<15;k++) frcd[k] = (MRTFrc!=NULL) ? (double)MRTFrc[k*Nl*Ncells+c] : 0.0;

        double fd[15], fnd[15];
        #pragma unroll
        for (size_t k=0;k<15;k++) fd[k] = F[FIDX(Ncells,Nneigh,il,k,ic)];
        MRTCollideD3Q15(fd,rho,veff.x,veff.y,veff.z,FF.x,FF.y,FF.z,dt,
                        s_rho,s_e,s_sai,s_j,s_q,s_v,s_pi,frcd,srcd,fnd);
        #pragma unroll
        for (size_t k=0;k<15;k++) Ftemp[FIDX(Ncells,Nneigh,il,k,ic)] = fd[k]-(real)fnd[k];
    }
}

}

#endif // USE_CUDA

#endif //MECHSYS_LBM_CUH
