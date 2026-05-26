#include <iostream>
#include <fstream>
#include <vector>



using namespace std;
 
typedef vector<double> Matrix1D;
typedef vector<Matrix1D> Matrix2D;
typedef vector<Matrix2D> Matrix3D;

 #ifndef Intialisation_H
 #define Initialisation_H
 class Initialisation{
public:
    Initialisation();
    Initialisation(int,int,int,int,int,int,int,int,int,int,int,int,int,int,int,
				int,int,int,int,int,int,int,int,int,int,int,int);
    ~Initialisation();
    void getInitial(int,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &, 
					Matrix1D &,Matrix1D &,Matrix1D &,double&);
	void getBoundaryValuesVelocity(Matrix1D &,Matrix1D &,Matrix1D &,int,int);
	void getBoundaryValuesVelocity(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,int,int);
    void getBoundaryValuesPressure(Matrix1D &,int,int);
    /*
    double boundaryConditions(double ,double ,double , int );*/
private:
    int ni,nj,nk,BCLU,BCRU,BCBU,BCTU,BCRRU,BCFU,BCLV,BCRV,BCBV,BCTV,BCRRV,BCFV;
    int BCLW,BCRW,BCBW,BCTW,BCRRW,BCFW,BCLP,BCRP,BCBP,BCTP,BCRRP,BCFP;

 };

 #endif // Intialisation_H
