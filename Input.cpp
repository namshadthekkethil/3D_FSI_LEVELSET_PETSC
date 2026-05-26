#include "Input.h"



Input::Input()
{

}

Input::~Input()
{

}

void Input::getInput(int& hault, double& Re, int& body)
{
    ifstream input_file;
    input_file.open("Input_files/input.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening Input File"<<endl;
    }

    input_file>>hault>>Re>>body;   //body=0 if no solid present, 1 otherwise
	
    input_file.close();
}



void Input::getGridSize(int& ni, int& nj, int& nk, int& i_start_weno,int& i_end_weno,int& j_start_weno,int& j_end_weno, int& k_start_weno, int& k_end_weno, double& dx_finest,double& dy_finest, double& dz_finest)
{
    ifstream input_file;
    input_file.open("Input_files/grid_size.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening grid_size.dat"<<endl;
    }

    input_file>>ni>>nj>>nk>>i_start_weno>>i_end_weno>>j_start_weno>>j_end_weno>>k_start_weno>>k_end_weno>>dx_finest>>dy_finest>>dz_finest;
    input_file.close();
}



void Input::getResidual(double& residVelPred,double& residPressure,double& residMass)
{
    ifstream input_file;
    input_file.open("Input_files/residuals.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening residuals.dat"<<endl;
    }

    input_file>>residVelPred>>residPressure>>residMass;
    input_file.close();
}


void Input::getGrid(int ni, int nj, int nk, Matrix1D &xGrid, Matrix1D &yGrid, Matrix1D &zGrid, Matrix1D &dX, Matrix1D &dY, Matrix1D &dZ)
{
    double newWidthCell;
    ifstream input_file;
    input_file.open("Input_files/xgridpoints_new.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening xgridpoints.dat"<<endl;
    }
    
    xGrid.resize(ni,0);
    yGrid.resize(nj,0);
    zGrid.resize(nk,0);
    dX.resize(ni);
    dY.resize(nj);
    dZ.resize(nk);

    for(int i=0; i<ni; i++)
    {
        input_file>> xGrid[i];
        
        if(i==0)
            newWidthCell=0;
        else
            newWidthCell=2*(xGrid[i]-(xGrid[i-1]+(dX[i-1]/2.0)));
        dX[i]=newWidthCell;
    }
    input_file.close();

    input_file.open("Input_files/ygridpoints_new.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening ygridpoints.dat"<<endl;
    }


    for(int i=0; i<nj; i++)
    {
        input_file>>yGrid[i];
        if(i==0)
            newWidthCell=0;
        else
            newWidthCell=2*(yGrid[i]-(yGrid[i-1]+(dY[i-1]/2.0)));
        dY[i]=newWidthCell;
    }
    input_file.close();
    
    
    input_file.open("Input_files/zgridpoints_new.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening zgridpoints.dat"<<endl;
    }


    for(int i=0; i<nk; i++)
    {
        input_file>>zGrid[i];
        if(i==0)
            newWidthCell=0;
        else
            newWidthCell=2*(zGrid[i]-(zGrid[i-1]+(dZ[i-1]/2.0)));
        dZ[i]=newWidthCell;
    }
    input_file.close();	
}



void Input::getTimeStep(double& delt,int& iterations_per_cycle)
{
        ifstream input_file;
        input_file.open("Input_files/time_step.dat");

        if(input_file.fail())
        {
            cerr<<"Error opening time_step.dat"<<endl;
        }

        input_file>>delt>>iterations_per_cycle;
        input_file.close();
}



void Input::getBoundaryType(int& BCLU,int& BCRU,int& BCBU,int& BCTU,int& BCRRU,int& BCFU,int& BCLV,int& BCRV,int& BCBV,int& BCTV,int& BCRRV,int& BCFV,
							int& BCLW,int& BCRW,int& BCBW,int& BCTW,int& BCRRW,int& BCFW,int& BCLP,int& BCRP,int& BCBP,int& BCTP,int& BCRRP,int& BCFP)
{
	
    ifstream input_file;
    input_file.open("Input_files/boundary_type.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening boundary_type.dat"<<endl;
    }

    input_file>>BCLU>>BCRU>>BCBU>>BCTU>>BCRRU>>BCFU>>BCLV>>BCRV>>BCBV>>BCTV>>BCRRV>>BCFV;
    input_file>>BCLW>>BCRW>>BCBW>>BCTW>>BCRRW>>BCFW>>BCLP>>BCRP>>BCBP>>BCTP>>BCRRP>>BCFP;
    input_file.close();
}

void Input::getSphereParam(double& xcen, double& ycen, double& zcen,double& radius)
{
	ifstream file1;
	file1.open("Input_files/sphere_parameters.dat");
	
	if(file1.fail())
	{
		cerr<<"Error opening sphere_parameters.dat"<<endl;
	}
	
	file1>>xcen>>ycen>>zcen>>radius;
	file1.close();
}

void Input::getVIV(int& viv)
{
	ifstream input_file;
    input_file.open("Input_files/VIV.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening VIV.dat"<<endl;
    }
    
    input_file>>viv;
    input_file.close();
}


void Input::getVIVparameters(double& mass,double& zeta,double& f)
{
	ifstream input_file;
    input_file.open("Input_files/VIV_parameters.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening VIV_parameters.dat"<<endl;
    }
    
    input_file>>mass>>zeta>>f;
    input_file.close();
}


void Input::getSolidGrid(int& nnodes, int& nelements, Matrix1D &xnode, Matrix1D &ynode, Matrix1D &znode, Matrix1D &node1, Matrix1D &node2, Matrix1D &node3)
{
	ifstream input_file;
	input_file.open("Input_files/Solid_grid.dat");
	
	if(input_file.fail())
    {
        cerr<<"Error opening Solid_grid.dat"<<endl;
    }
    
    input_file >> nnodes >> nelements;
    xnode.resize(nnodes);	 ynode.resize(nnodes);	  znode.resize(nnodes);
    node1.resize(nelements); node2.resize(nelements); node3.resize(nelements);
    
    for(int i=0; i<nnodes; i++)
    	input_file >> xnode[i] >> ynode[i] >> znode[i];
		
	for(int i=0; i<nelements; i++)
		input_file >> node1[i] >> node2[i] >> node3[i];
		
	input_file.close();	
}


void Input::getEllipsoidParam(double& a_E, double& b_E, double& c_E)
{
	ifstream f1;
	f1.open("Input_files/Ellipsoid_axes.dat");
	
	if(f1.fail())
    {
        cerr<<"Error opening Ellipsoid_axes.dat"<<endl;
    }
    
    f1 >> a_E >> b_E >> c_E;
    
    f1.close();
}
