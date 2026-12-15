/************************************************************************
 * MechSys - Open Library for Mechanical Systems                        *
 * Copyright (C) 2009 Sergio Galindo                                    *
 *                                                                      *
 * This program is free software: you can redistribute it and/or modify *
 * it under the terms of the GNU General Public License as published by *
 * the Free Software Foundation, either version 3 of the License, or    *
 * (at your option) any later version.                                  *
 *                                                                      *
 * This program is distributed in the hope that it will be useful,      *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of       *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the         *
 * GNU General Public License for more details.                         *
 *                                                                      *
 * You should have received a copy of the GNU General Public License    *
 * along with this program. If not, see <http://www.gnu.org/licenses/>  *
 ************************************************************************/

// Single Fracture flow: a pressure driven flow between the walls at z = 0 and
// z = nz-1, driven by the density boundary conditions of Setup (rhobc[0] at the
// inlet, rhobc[1] at the outlet).  The mean streamwise velocity is compared
// with the Poiseuille value v_th of the channel
//
//   v_th = dx/dt * (nz-2)^2/(12 (tau-1/2)) * (rhobc[0]-rhobc[1])/nx
//
// The collide is set by the --mrt / --srt flag: MRTD3Q15 is the D3Q15 MRT
// (CollideMRTD3Q15 at Nl==1, lib/flbm/lbm.cuh), SRT is the built-in
// CollideSC with Sc = 0, i.e. laminar BGK.  A tau sweep is a shell loop over
// nu, since tau = 3 nu dt/dx^2 + 1/2:
//
//   for tau in 0.6 0.8 1.0 1.2; do
//       ./tclbm05 1 `echo "($tau-0.5)/3" | bc -l` 1 1 --mrt --profile
//   done
//
// --profile writes <FileKey>_prof.csv (z u_x) with the mean profile.

// MechSys
#include <mechsys/flbm/Domain.h>

struct UserData
{
    thrust::device_vector<real> rhobc;
    real                     * prhobc;
    double            dt;
    double            dx;
    std::ofstream oss_ss;
};

__global__ void Left_BC(real * PBC, bool * IsSolid, real * F, real3 * Vel, real * Rho, FLBM::lbm_aux * lbmaux)
{
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Ny*lbmaux[0].Nz) return;

    size_t ib  = ic*lbmaux[0].Nx;
    if (!IsSolid[ib])
    {
        // F is direction-major now (FLBM::FIDX in flbm/lbm.cuh), so the
        // populations of a cell are not contiguous: gather them first and
        // scatter them back once the boundary values have been computed.
        real f[27];
        for (size_t k=0;k<lbmaux[0].Nneigh;k++) f[k] = F[FLBM::FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ib)];
        f[1] = 1.0/3.0*(-2*f[0]-4*f[10]-4*f[12]-4*f[14]-f[2]-2*f[3]-2*f[4]-2*f[5]-2*f[6]-4*f[8]+2*PBC[0]);
        f[7] = 1.0/24.0*(-2*f[0]-4*f[10]-4*f[12]-4*f[14]-4*f[2] +f[3]-5*f[4]  +f[5]-5*f[6]+20*f[8]+2*PBC[0]);
        f[9] = 1.0/24.0*(-2*f[0]+20*f[10]-4*f[12]-4*f[14]-4*f[2]+f[3]-5*f[4]-5*f[5]+f[6]-4*f[8]+2*PBC[0]);
        f[11]= 1.0/24.0*(-2*f[0]-4*f[10]+20*f[12]-4*f[14]-4*f[2]-5*f[3]+f[4]  +f[5]-5*f[6]-4*f[8]+2*PBC[0]);
        f[13]= 1.0/24.0*(-2*f[0]-4*f[10]-4 *f[12]+20*f[14]-4*f[2]-5*f[3]+  f[4]-5*f[5]+f[6]-4*f[8]+2*PBC[0]);

        for (size_t k=0;k<lbmaux[0].Nneigh;k++) F[FLBM::FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ib)] = f[k];
        Rho   [ib] = 0.0;
        Vel   [ib] = make_real3(0.0,0.0,0.0);
        for(size_t k=0;k<lbmaux[0].Nneigh;k++)
        {
            Rho[ib] += f[k];
            Vel[ib] = Vel[ib] + f[k]*lbmaux[0].C[k];
        }
        Vel[ib] = (lbmaux[0].Cs/Rho[ib])*Vel[ib];
    }
}

__global__ void Right_BC(real * PBC, bool * IsSolid, real * F, real3 * Vel, real * Rho, FLBM::lbm_aux * lbmaux)
{
    size_t ic = threadIdx.x + blockIdx.x * blockDim.x;
    if (ic>=lbmaux[0].Ny*lbmaux[0].Nz) return;

    size_t ib  = (ic+1)*lbmaux[0].Nx-1;
    if (!IsSolid[ib])
    {
        real f[27];
        for (size_t k=0;k<lbmaux[0].Nneigh;k++) f[k] = F[FLBM::FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ib)];

        f[2] = 1/3.0* (-2*f[0]-f[1]-2*(2*f[11]+2*f[13]+f[3]+f[4]+f[5]+f[6]+2*f[7]+2*f[9]-PBC[1]));
        f[8] = 1/24.0*(-2*f[0] - 4*f[1] - 4*f[11] - 4*f[13] - 5*f[3] + f[4] - 5*f[5] + f[6] +20*f[7] - 4*f[9] + 2*PBC[1]);
        f[10]= 1/24.0*(-2*f[0] - 4*f[1] - 4*f[11] - 4*f[13] - 5*f[3] + f[4] + f[5] - 5*f[6] - 4*f[7] + 20*f[9] + 2*PBC[1]) ;
        f[12]= 1/24.0*(-2*f[0] - 4*f[1] + 20*f[11] - 4*f[13] + f[3] - 5*f[4] - 5*f[5] + f[6] -  4*f[7] - 4*f[9] + 2*PBC[1]);
        f[14]= 1/24.0*(-2*f[0] - 4*f[1] - 4*f[11] + 20*f[13] + f[3] - 5*f[4] + f[5] - 5*f[6] -  4*f[7] - 4*f[9] + 2*PBC[1]);

        for (size_t k=0;k<lbmaux[0].Nneigh;k++) F[FLBM::FIDX(lbmaux[0].Ncells,lbmaux[0].Nneigh,0,k,ib)] = f[k];
        Rho   [ib] = 0.0;
        Vel   [ib] = make_real3(0.0,0.0,0.0);
        for(size_t k=0;k<lbmaux[0].Nneigh;k++)
        {
            Rho[ib] += f[k];
            Vel[ib] = Vel[ib] + f[k]*lbmaux[0].C[k];
        }
        Vel[ib] = (lbmaux[0].Cs/Rho[ib])*Vel[ib];
    }
}

void Setup (FLBM::Domain & dom, void * UD)
{
    UserData & dat = (*static_cast<UserData *>(UD));
    Left_BC<<<dom.Ndim(1)*dom.Ndim(2)/256+1,256>>>(dat.prhobc,dom.pIsSolid,dom.pF,dom.pVel,dom.pRho,dom.plbmaux);
    cudaDeviceSynchronize();
    Right_BC<<<dom.Ndim(1)*dom.Ndim(2)/256+1,256>>>(dat.prhobc,dom.pIsSolid,dom.pF,dom.pVel,dom.pRho,dom.plbmaux);
    cudaDeviceSynchronize();
}

void Report (FLBM::Domain & dom, void * UD)
{
    UserData & dat = (*static_cast<UserData *>(UD));
    if (dom.IsFirstTime)
    {
        dom.IsFirstTime = false;
        String fs;
        fs.Printf("%s_per.res",dom.FileKey.CStr());
        dat.oss_ss.open(fs.CStr());
        dat.oss_ss << Util::_10_6 << "Time" << Util::_8s << "V_ave" << Util::_8s << "V_th" << Util::_8s << "V_ave/V_th \n";
    }
    double vave = 0.0;
    for (size_t k=1;k<dom.Ndim(2)-1;k++)
    {
        vave += dom.Vel[0][dom.Ndim(0)/2][dom.Ndim(1)/2][k](0);
    }
    vave /= dom.Ndim(2)-2;

    double vth = dat.dx/dat.dt*(dom.Ndim(2)-2)*(dom.Ndim(2)-2)/(12.0*(dom.Tau[0]-0.5))*(dat.rhobc[0]-dat.rhobc[1])/dom.Ndim(0);

    dat.oss_ss << Util::_10_6 << dom.Time << Util::_8s << vave << Util::_8s << vth << Util::_8s << vave/vth << std::endl;
}

// Streamwise velocity against z, mean over the slab nx/4 <= x < 3nx/4 (away
// from the two density boundaries) and all y: one line per open layer.
void WriteProfile (FLBM::Domain & dom, char const * FileKey)
{
    String fn;
    fn.Printf("%s_prof.csv",FileKey);
    std::ofstream f(fn.CStr());
    f << "z u_x\n";
    for (size_t k=1;k<dom.Ndim(2)-1;k++)
    {
        double u = 0.0;
        size_t n = 0;
        for (size_t i=dom.Ndim(0)/4;i<3*dom.Ndim(0)/4;i++)
        for (size_t j=0;j<dom.Ndim(1);j++)
        {
            u += dom.Vel[0][i][j][k](0);
            ++n;
        }
        f << k << " " << u/n << "\n";
    }
}

int main(int argc, char **argv) try
{
    bool mrt = true;
    bool profile = false;
    std::vector<char const *> args;
    for (int i=1;i<argc;++i)
    {
        if      (strcmp(argv[i],"--srt")    ==0) mrt = false;
        else if (strcmp(argv[i],"--mrt")    ==0) mrt = true;
        else if (strcmp(argv[i],"--profile")==0) profile = true;
        else                                     args.push_back(argv[i]);
    }

    size_t Nproc = 1;
    double nu    = 1.0/6.0;
    double dx    = 1.0;
    double dt    = 1.0;
    if (args.size()>=1) Nproc = atoi(args[0]);
    if (args.size()>=2) nu    = atof(args[1]);
    if (args.size()>=3) dx    = atof(args[2]);
    if (args.size()>=4) dt    = atof(args[3]);

    size_t nx = 100;
    size_t ny = 6;
    size_t nz = 10;
    FLBM::Domain Dom(D3Q15, nu, iVec3_t(nx,ny,nz), dx, dt);

    UserData dat;
    Dom.UserData = &dat;
    Dom.Sc = 0.0;
    Dom.CollideMethod = mrt ? MRTD3Q15 : SRT;

    dat.rhobc.resize(2);
    dat.rhobc[1]  = 1.0;
    dat.rhobc[0]  = 1.03;
    dat.prhobc = thrust::raw_pointer_cast(dat.rhobc.data());
    dat.dx      = dx;
    dat.dt      = dt;

    //Assigning solid boundaries at top and bottom
    for (size_t i=0;i<nx;i++)
    for (size_t j=0;j<ny;j++)
    {
        Dom.IsSolid[0][i][j][0]    = true;
        Dom.IsSolid[0][i][j][nz-1] = true;
    }

    for (size_t ix=0;ix<nx;ix++)
    for (size_t iy=0;iy<ny;iy++)
    for (size_t iz=0;iz<nz;iz++)
    {
        Vec3_t v(0.0,0.0,0.0);
        iVec3_t idx(ix,iy,iz);
        Dom.Initialize(0,idx,1.0,v);
    }

    String key;
    key.Printf("single_%s_t%.2f",mrt?"mrt":"srt",Dom.Tau[0]);
    Dom.Solve(1.0e4*dt,1.0e2*dt,Setup,Report,key.CStr(),true,Nproc);
    if (profile)
    {
        Dom.DnLoadDevice();   // the host Vel lags the device once Solve returns
        WriteProfile(Dom,key.CStr());
    }
    dat.oss_ss.close();
}
MECHSYS_CATCH
