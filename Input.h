#include <iostream>
#include<fstream>
#include<string>
#include<vector>

using namespace std;

typedef vector<double> Matrix1D;
typedef vector<Matrix1D> Matrix2D;
typedef vector<Matrix2D> Matrix3D;

#ifndef Input_H
#define Input_H
class Input{
public:
    Input();
    ~Input();
    void getInput(int&, double&, int&);
    void getGridSize(int&, int&, int&, int&, int&, int&, int&, int&, int&, double&, double&, double&);
    void getResidual(double&,double&,double&);
    void getGrid(int, int, int, Matrix1D &, Matrix1D &, Matrix1D &, Matrix1D &, Matrix1D &, Matrix1D &);
    void getTimeStep(double&, int&);
    void getBoundaryType(int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int& ,int&, int&, int&, int&, int&, int&, int&);
    void getSphereParam(double&, double&, double&, double&);
    void getVIV(int& viv);
	void getVIVparameters(double&, double&, double&);
	void getSolidGrid(int&, int&, Matrix1D &, Matrix1D &, Matrix1D &, Matrix1D &, Matrix1D &, Matrix1D &);
	void getEllipsoidParam(double&, double&, double&);
private:
	int newIbShape;
};

#endif
