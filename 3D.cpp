#include <iostream>
#include "UnsteadyLoop.h"
#include <petscksp.h>
#include "timer.h"

using namespace std;


int main(int argc,char **args)
{
	PetscInitialize(&argc,&args,(char*)0,"3D.cpp");
	
	UnsteadyLoop unsteady_loop;
	unsteady_loop.calcLoop();
	//cout << "Solution complete" << endl;
	
	PetscFinalize();
	
}

