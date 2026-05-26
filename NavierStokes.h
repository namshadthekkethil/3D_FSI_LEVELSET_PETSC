#include <iostream>
#include <fstream>
#include <vector>
#include "timer.h"
#include <petscksp.h>

using namespace std;

typedef vector<double> Matrix1D;
typedef vector<Matrix1D> Matrix2D;
typedef vector<Matrix2D> Matrix3D;

typedef vector<int> Matrix1I;
typedef vector<Matrix1I> Matrix2I;
typedef vector<Matrix2I> Matrix3I;

#ifndef NavierStokes_H
#define NavierStokes_H
class NavierStokes{
public:
    NavierStokes();
    NavierStokes(int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,int ,double ,double ,double ,double ,double ,double ,double ,double,int );
    ~NavierStokes();
    void getMassLoop(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,
					 Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,double,int,int);
    void getInitialValues(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &);
    void getInitialFaceVelocity(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &);
    void getVelAdvCoeff(Matrix1D &,Matrix1D &,Matrix1D &);
    void getDiffCoeff(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &);
    void getMatrixPressure(Mat A,Matrix1D &,Matrix1I &,Matrix1D &,Matrix1D &,Matrix1D &);
    void getVelCoeff(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &);
    void U_VelocityPrediction(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1I &);
    void V_VelocityPrediction(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1I &);
    void W_VelocityPrediction(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1I &);
    void PressureSolver(Matrix1D &,Mat A,Matrix1I &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &);
    void getFaceVelocity(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &);
    void getVelocity(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &);


private:
    int ni,nj,nk,fluidcells,BCLU,BCRU,BCBU,BCTU,BCRRU,BCFU,BCLV,BCRV,BCBV,BCTV,BCRRV,BCFV;
    int BCLW,BCRW,BCBW,BCTW,BCRRW,BCFW,BCLP,BCRP,BCBP,BCTP,BCRRP,BCFP;
    double delt,dx,dy,dz,Re,residVelPred,residPressure,residMass;
    Matrix1D ueast,vnorth,wfront;
    Matrix1D coeff1x,coeff2x,coeff1y,coeff2y,coeff1z,coeff2z;
    Matrix1D signcell;
    Matrix1D coeff1e,coeff2e,coeff3e,coeff4e,coeff5e,coeff6e,coeff1w,coeff2w,coeff3w,coeff4w,coeff5w,coeff6w;
    Matrix1D coeff1n,coeff2n,coeff3n,coeff4n,coeff5n,coeff6n,coeff1s,coeff2s,coeff3s,coeff4s,coeff5s,coeff6s;
    Matrix1D coeff1f,coeff2f,coeff3f,coeff4f,coeff5f,coeff6f,coeff1rr,coeff2rr,coeff3rr,coeff4rr,coeff5rr,coeff6rr; //front and rear
    Matrix1D DiffE,DiffW,DiffN,DiffS,DiffP,DiffF,DiffRR,DiffRhsX,DiffRhsY,DiffRhsZ;
    Matrix1D AdvE,AdvW,AdvN,AdvS,AdvRR,AdvF,AdvP,AdvEE,AdvWW,AdvNN,AdvSS,AdvRRR,AdvFF,AdvRhsX,AdvRhsY,AdvRhsZ;
    
    double max(double,double);
    double min(double,double);
    double SqNorm(Matrix1D &,Matrix1D &);
    
    int rank, Istart, Iend, np;
    int TotalFluidcells, ni_total;
    void FaceVelSync();
    void UVWSync(Matrix1D &,Matrix1D &,Matrix1D &);
    void PressureSync(Matrix1D &);
    void FacePressureSync(Matrix1D &);
};
#endif // NavierStokes_H
