#include <iostream>
#include <fstream>
#include <vector>
#include "Input.h"
#include "Initialisation.h"
#include "LevelSet.h"
#include "Frame.h"
#include <stdio.h>
#include "NavierStokes.h"
#include "timer.h"
#include <petscksp.h>
#include "PostProcess.h"

using namespace std;

typedef vector<double> Matrix1D;

#ifndef UnsteadyLoop_H
#define UnsteadyLoop_H
class UnsteadyLoop{
public:

    UnsteadyLoop();
    ~UnsteadyLoop();
    void calcLoop();
    int hault, body; 
    double Re;
    int ni, nj, nk;
    int i_start_weno, i_end_weno, j_start_weno, j_end_weno, k_start_weno, k_end_weno;
    double dx_finest, dy_finest, dz_finest;
    Matrix1D xGrid, yGrid,zGrid;
    Matrix1D dX,dY,dZ;
    double delt, restart_time, ttime;
    int time_count;
    int iterations_per_cycle;
    int BCLU, BCRU, BCBU, BCTU, BCRRU, BCFU;
    int BCLV, BCRV, BCBV, BCTV, BCRRV, BCFV;
    int BCLW, BCRW, BCBW, BCTW, BCRRW, BCFW;
    int BCLP, BCRP, BCBP, BCTP, BCRRP, BCFP;
    double resid_vel_pred,resid_pressure,resid_mass_loop;
    int fluidStructure;
    double rho_s,mu_s,E_s;
    Matrix1D ucell, vcell, wcell, pcell, zetacell;
    Matrix1D ucellold, vcellold, wcellold, zetacellold;
    Matrix1D u_body, v_body, w_body;
    Matrix1D xintface,yintface,zintface;
    int fluidcells;
    int fstart,fend,finterv;
    int acc;
    int viv;
    double mass, zeta, f;
    double displacement_y, displacement_old_y;
    double velocity_y, velocity_old_y;
    double viv_residual_y;
    
    /////For parallelization////
    int rank, np;
    int Istart, Iend;
    Matrix1D u_complete, v_complete, w_complete, P_complete, zeta_complete;
    Matrix1D xGrid_p, dX_p;
    void gatherData();
    void UVWZetaSync();
    void ZetaSync();
    void IntfaceSync();
    void scatterData();
    /////For parallelization////
    
    //For Ellipsoid/
    double a_E, b_E, c_E;
};

#endif
