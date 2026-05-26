#include <iostream>
#include <vector>
#include <math.h>
#include <fstream>
#include <functional>


using namespace std;

typedef vector<double> Matrix1D;

#ifndef LevelSet_H
#define LevelSet_H
class LevelSet{
public:
    LevelSet();
    //LevelSet(int,int,int,int,int,int,int,int,int,double,double,double);
    ~LevelSet();
    void SetLevelSet(int,int,int,int,int,int,int,int,int,double,double,double);
    void getLevelSet(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,double,int,double,double,double);
    void getBodyVelocity(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,double);
    void getInterface(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,int,int);
    int getFluidcells(int,int,int,Matrix1D &,int,int);
	int check_intersection(Matrix1D, Matrix1D, Matrix1D, Matrix1D, double, double, double);
private:
    int ni,nj,nk;
    int istart,iend,jstart,jend,kstart,kend;
    double dx,dy,dz;

};
#endif // LevelSet_H
