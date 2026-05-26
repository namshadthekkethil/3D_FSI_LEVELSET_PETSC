#include <iostream>
#include <fstream>
#include <vector>
#include <sstream>
#include <string.h>
#include <vector>

using namespace std;
typedef vector<double> Matrix1D;

#ifndef Frame_H
#define Frame_H

class Frame{

public:
    Frame();
    ~Frame();
    void getFrame(int&,int&,int&);
    void plotFrame(Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,Matrix1D &,int,int,int,int);
    //void plotRestart(Array2D& ,Array2D& ,Array2D& ,int ,int ,int ,int ,double,double);
    int fstart,fend,finterv;
    
private:
    int counter,ni,nj;
};

#endif // Frame_H
