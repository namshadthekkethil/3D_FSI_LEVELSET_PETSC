#include <iostream>
#include <vector>
#include <fstream>
#include <petscksp.h>

using namespace std;

typedef vector<double> Matrix1D;

#ifndef PostProcess_H
#define PostProcess_H
class PostProcess{
public:
    PostProcess();
    PostProcess(int, int,int, int, int, int,double,int,int,int);
    ~PostProcess();
    void getDragWS(Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,double,int,int);
    void getLiftWS(Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,double,int,int);
    void getLateralWS(Matrix1D&,Matrix1D&,Matrix1D&,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D& ,Matrix1D&,double,int,int);
    void plotDrag(double,double,int,double,double,double);
    void plotLift(double,double,int,double,double,double);
    void plotLateral(double,double,int,double,double,double);
    double cdmws,cdpws,cdvws,cduws,cdws,clmws,clpws,clvws,cluws,clws,czmws,czpws,czvws,czuws,czws;
    double cdmwstotal,cdpwstotal,cdvwstotal,cduwstotal,cdwstotal,clmwstotal,clpwstotal,clvwstotal,cluwstotal,clwstotal,czmwstotal,czpwstotal,czvwstotal,czuwstotal,czwstotal;
    
private:
    int ibegin,istop,jbegin,jstop,kbegin,kstop;    
    double Re;
    int ni,nj,nk;
};
#endif // PostProcess_H
