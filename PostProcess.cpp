#include "PostProcess.h"

PostProcess::PostProcess()
{

}

PostProcess::PostProcess(int newIbegin, int newIstop,int newJbegin, int newJstop, int newKbegin, int newKstop,double newRe,int NI,int NJ,int NK)
{
    ibegin=newIbegin;
    istop=newIstop;
    jbegin=newJbegin;
    jstop=newJstop;
    kbegin=newKbegin;
    kstop=newKstop;
    Re=newRe;
    ni=NI;
    nj=NJ;
    nk=NK;
}

PostProcess::~PostProcess()
{

}


void PostProcess::getDragWS(Matrix1D& xcell,Matrix1D& ycell,Matrix1D& zcell,Matrix1D& dX,Matrix1D& dY,Matrix1D& dZ,Matrix1D& ucell,Matrix1D& vcell,Matrix1D& wcell,Matrix1D& pcell,Matrix1D& zetacell,Matrix1D& ucellold,double delt,int rank,int Istart)
{
	int index1,index2;
	cdmws=0., cdpws=0., cdvws=0., cduws=0., cdws=0.;
	
	for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			for(int k=kbegin; k<=kstop; k++)
			{ 
				index1 = i*nj*nk + j*nk + k;
				
				if((i-2+Istart) == ibegin)
					cdmws +=  (-ucell[index1]*dY[j]*dZ[k]*ucell[index1]);
    
				if((i-2+Istart) == istop)
					cdmws +=  (ucell[index1]*dY[j]*dZ[k]*ucell[index1]);
			}
		}
	}
	
	
	for(int i=2; i<ni-2; i++)
	{
		for(int k=kbegin; k<=kstop; k++)
		{
			index1 = i*nj*nk + jbegin*nk + k;
			index2 = i*nj*nk + jstop*nk + k;
			
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				cdmws += (vcell[index2]*dX[i]*dZ[k]*ucell[index2]) - (vcell[index1]*dX[i]*dZ[k]*ucell[index1]);
		}
	}


	for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			index1 = i*nj*nk + j*nk + kbegin;
			index2 = i*nj*nk + j*nk + kstop;
			
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				cdmws += (wcell[index2]*dX[i]*dY[j]*ucell[index2]) - (wcell[index1]*dX[i]*dY[j]*ucell[index1]);
		}
	}
	
    
    for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			for(int k=kbegin; k<=kstop; k++)
			{
				index1 = i*nj*nk + j*nk + k;
								
				if((i-2+Istart) == ibegin) 
					cdpws +=  pcell[index1]*dY[j]*dZ[k];
					
				if((i-2+Istart) == istop)	
					cdpws += -pcell[index1]*dY[j]*dZ[k];
			}
		}
	}
    

    for(int i=2; i<ni-2; i++)
    {
        for(int j=jbegin; j<=jstop; j++)
        {
			for(int k=kbegin; k<=kstop; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				{
					if(zetacell[index1]>0)
						cduws +=  (ucell[index1]-ucellold[index1])*dX[i]*dY[j]*dZ[k]/delt;
				}
			}
		}
	}

	
	for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			for(int k=kbegin; k<=kstop; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				index2 = (i-1)*nj*nk + j*nk + k;
				if((i-2+Istart) == ibegin)
					cdvws += -(1.0/Re)*((ucell[index1]-ucell[index2])/(xcell[i]-xcell[i-1]))*dY[j]*dZ[k];
				
				index2 = (i+1)*nj*nk + j*nk + k;
				if((i-2+Istart) == istop)
					cdvws += (1.0/Re)*((ucell[index2]-ucell[index1])/(xcell[i+1]-xcell[i]))*dY[j]*dZ[k];
			}
		}
	}
		
    
    for(int i=2; i<ni-2; i++)
	{
		for(int k=kbegin; k<=kstop; k++)
		{
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
			{
				index1 = i*nj*nk + jbegin*nk + k;
				index2 = i*nj*nk + (jbegin-1)*nk + k;
				cdvws +=  -(1.0/Re)*((ucell[index1]-ucell[index2])/(ycell[jbegin]-ycell[jbegin-1]))*dX[i]*dZ[k];
				
				index1 = i*nj*nk + jstop*nk + k;
				index2 = i*nj*nk + (jstop+1)*nk + k;
				cdvws +=  +(1.0/Re)*((ucell[index2]-ucell[index1])/(ycell[jstop+1]-ycell[jstop]))*dX[i]*dZ[k];
			}
		}
    }
    
    
    for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
			{
				index1 = i*nj*nk + j*nk + kbegin;
				index2 = i*nj*nk + j*nk + (kbegin-1);
				cdvws +=  -(1.0/Re)*((ucell[index1]-ucell[index2])/(zcell[kbegin]-zcell[kbegin-1]))*dX[i]*dY[j];
				
				index1 = i*nj*nk + j*nk + kstop;
				index2 = i*nj*nk + j*nk + (kstop+1);
				cdvws +=  +(1.0/Re)*((ucell[index2]-ucell[index1])/(zcell[kstop+1]-zcell[kstop]))*dX[i]*dY[j];
			}
		}
    }
    

    cdws= -cdmws + cdpws + cdvws - cduws;
    
    if(rank != 0)
    {
		MPI_Send(&cdws,1,MPI_DOUBLE,0,1,MPI_COMM_WORLD);
		MPI_Send(&cdmws,1,MPI_DOUBLE,0,2,MPI_COMM_WORLD);
		MPI_Send(&cdpws,1,MPI_DOUBLE,0,3,MPI_COMM_WORLD);
		MPI_Send(&cdvws,1,MPI_DOUBLE,0,4,MPI_COMM_WORLD);
		MPI_Send(&cduws,1,MPI_DOUBLE,0,5,MPI_COMM_WORLD);
	}
}


void PostProcess::getLiftWS(Matrix1D& xcell,Matrix1D& ycell,Matrix1D& zcell,Matrix1D& dX,Matrix1D& dY,Matrix1D& dZ,Matrix1D& ucell,Matrix1D& vcell,Matrix1D& wcell,Matrix1D& pcell,Matrix1D& zetacell,Matrix1D& vcellold,double delt,int rank,int Istart)
{
	int index1,index2;
	clmws=0,clpws=0,clvws=0,cluws=0,clws=0;
	
	for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			for(int k=kbegin; k<=kstop; k++)
			{ 
				index1 = i*nj*nk + j*nk + k;
				
				if((i-2+Istart) == ibegin)
					clmws +=  (-vcell[index1]*dY[j]*dZ[k]*ucell[index1]);
    
				if((i-2+Istart) == istop)
					clmws +=  (vcell[index1]*dY[j]*dZ[k]*ucell[index1]);
			}
		}
	}
	
	
	for(int i=2; i<ni-2; i++)
	{
		for(int k=kbegin; k<=kstop; k++)
		{
			index1 = i*nj*nk + jbegin*nk + k;
			index2 = i*nj*nk + jstop*nk + k;
			
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				clmws += (vcell[index2]*dX[i]*dZ[k]*vcell[index2]) - (vcell[index1]*dX[i]*dZ[k]*vcell[index1]);
		}
	}


	for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			index1 = i*nj*nk + j*nk + kbegin;
			index2 = i*nj*nk + j*nk + kstop;
			
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				clmws += (wcell[index2]*dX[i]*dY[j]*vcell[index2]) - (wcell[index1]*dX[i]*dY[j]*vcell[index1]);
		}
	}
	
    
    for(int i=2; i<ni-2; i++)
	{
		for(int k=kbegin; k<=kstop; k++)
		{
			index1 = i*nj*nk + jbegin*nk + k;
			index2 = i*nj*nk + jstop*nk + k;
			
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				clpws +=  (pcell[index1] -pcell[index2])*dX[i]*dZ[k];
		}
	}
    

    for(int i=2; i<ni-2; i++)
    {
        for(int j=jbegin; j<=jstop; j++)
        {
			for(int k=kbegin; k<=kstop; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				{
					if(zetacell[index1]>0)
						cluws +=  (vcell[index1]-vcellold[index1])*dX[i]*dY[j]*dZ[k]/delt;
				}
			}
		}
	}

	
	for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			for(int k=kbegin; k<=kstop; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				index2 = (i-1)*nj*nk + j*nk + k;
				if((i-2+Istart) == ibegin)
					clvws += -(1.0/Re)*((vcell[index1]-vcell[index2])/(xcell[i]-xcell[i-1]))*dY[j]*dZ[k];
				
				index2 = (i+1)*nj*nk + j*nk + k;
				if((i-2+Istart) == istop)
					clvws += (1.0/Re)*((vcell[index2]-vcell[index1])/(xcell[i+1]-xcell[i]))*dY[j]*dZ[k];
			}
		}
	}
    
    for(int i=2; i<ni-2; i++)
	{
		for(int k=kbegin; k<=kstop; k++)
		{
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
			{
				index1 = i*nj*nk + jbegin*nk + k;
				index2 = i*nj*nk + (jbegin-1)*nk + k;
				clvws +=  -(1.0/Re)*((vcell[index1]-vcell[index2])/(ycell[jbegin]-ycell[jbegin-1]))*dX[i]*dZ[k];
				
				index1 = i*nj*nk + jstop*nk + k;
				index2 = i*nj*nk + (jstop+1)*nk + k;
				clvws +=  +(1.0/Re)*((vcell[index2]-vcell[index1])/(ycell[jstop+1]-ycell[jstop]))*dX[i]*dZ[k];
			}
		}
    }
    
    for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
			{
				index1 = i*nj*nk + j*nk + kbegin;
				index2 = i*nj*nk + j*nk + (kbegin-1);
				clvws +=  -(1.0/Re)*((vcell[index1]-vcell[index2])/(zcell[kbegin]-zcell[kbegin-1]))*dX[i]*dY[j];
				
				index1 = i*nj*nk + j*nk + kstop;
				index2 = i*nj*nk + j*nk + (kstop+1);
				clvws +=  +(1.0/Re)*((vcell[index2]-vcell[index1])/(zcell[kstop+1]-zcell[kstop]))*dX[i]*dY[j];
			}
		}
    }

    clws= -clmws + clpws + clvws - cluws;
    
    if(rank != 0)
    {
		MPI_Send(&clws,1,MPI_DOUBLE,0,6,MPI_COMM_WORLD);
		MPI_Send(&clmws,1,MPI_DOUBLE,0,7,MPI_COMM_WORLD);
		MPI_Send(&clpws,1,MPI_DOUBLE,0,8,MPI_COMM_WORLD);
		MPI_Send(&clvws,1,MPI_DOUBLE,0,9,MPI_COMM_WORLD);
		MPI_Send(&cluws,1,MPI_DOUBLE,0,10,MPI_COMM_WORLD);
	}
}


void PostProcess::getLateralWS(Matrix1D& xcell,Matrix1D& ycell,Matrix1D& zcell,Matrix1D& dX,Matrix1D& dY,Matrix1D& dZ,Matrix1D& ucell,Matrix1D& vcell,Matrix1D& wcell,Matrix1D& pcell,Matrix1D& zetacell,Matrix1D& wcellold,double delt,int rank,int Istart)
{
	int index1,index2;
	czmws=0,czpws=0,czvws=0,czuws=0,czws=0;
	
	for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			for(int k=kbegin; k<=kstop; k++)
			{ 
				index1 = i*nj*nk + j*nk + k;
				
				if((i-2+Istart) == ibegin)
					czmws +=  (-wcell[index1]*dY[j]*dZ[k]*ucell[index1]);
    
				if((i-2+Istart) == istop)
					czmws +=  (wcell[index1]*dY[j]*dZ[k]*ucell[index1]);
			}
		}
	}
	
	
	for(int i=2; i<ni-2; i++)
	{
		for(int k=kbegin; k<=kstop; k++)
		{
			index1 = i*nj*nk + jbegin*nk + k;
			index2 = i*nj*nk + jstop*nk + k;
			
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				czmws += (wcell[index2]*dX[i]*dZ[k]*vcell[index2]) - (wcell[index1]*dX[i]*dZ[k]*vcell[index1]);
		}
	}


	for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			index1 = i*nj*nk + j*nk + kbegin;
			index2 = i*nj*nk + j*nk + kstop;
			
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				czmws += (wcell[index2]*dX[i]*dY[j]*wcell[index2]) - (wcell[index1]*dX[i]*dY[j]*wcell[index1]);
		}
	}
	
    
    for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			index1 = i*nj*nk + j*nk + kbegin;
			index2 = i*nj*nk + j*nk + kstop;
			
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				czpws +=  (pcell[index1] -pcell[index2])*dX[i]*dY[j];
		}
	}
    

    for(int i=2; i<ni-2; i++)
    {
        for(int j=jbegin; j<=jstop; j++)
        {
			for(int k=kbegin; k<=kstop; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
				{
					if(zetacell[index1]>0)
						czuws +=  (wcell[index1]-wcellold[index1])*dX[i]*dY[j]*dZ[k]/delt;
				}
			}
		}
	}

	
	for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			for(int k=kbegin; k<=kstop; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				index2 = (i-1)*nj*nk + j*nk + k;
				if((i-2+Istart) == ibegin)
					czvws += -(1.0/Re)*((wcell[index1]-wcell[index2])/(xcell[i]-xcell[i-1]))*dY[j]*dZ[k];
				
				index2 = (i+1)*nj*nk + j*nk + k;
				if((i-2+Istart) == istop)
					czvws += (1.0/Re)*((wcell[index2]-wcell[index1])/(xcell[i+1]-xcell[i]))*dY[j]*dZ[k];
			}
		}
	}
    
    for(int i=2; i<ni-2; i++)
	{
		for(int k=kbegin; k<=kstop; k++)
		{
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
			{
				index1 = i*nj*nk + jbegin*nk + k;
				index2 = i*nj*nk + (jbegin-1)*nk + k;
				czvws +=  -(1.0/Re)*((wcell[index1]-wcell[index2])/(ycell[jbegin]-ycell[jbegin-1]))*dX[i]*dZ[k];
				
				index1 = i*nj*nk + jstop*nk + k;
				index2 = i*nj*nk + (jstop+1)*nk + k;
				czvws +=  +(1.0/Re)*((wcell[index2]-wcell[index1])/(ycell[jstop+1]-ycell[jstop]))*dX[i]*dZ[k];
			}
		}
    }
    
    for(int i=2; i<ni-2; i++)
	{
		for(int j=jbegin; j<=jstop; j++)
		{
			if( ((i-2+Istart) >= ibegin) && ((i-2+Istart) <= istop) )
			{
				index1 = i*nj*nk + j*nk + kbegin;
				index2 = i*nj*nk + j*nk + (kbegin-1);
				czvws +=  -(1.0/Re)*((wcell[index1]-wcell[index2])/(zcell[kbegin]-zcell[kbegin-1]))*dX[i]*dY[j];
				
				index1 = i*nj*nk + j*nk + kstop;
				index2 = i*nj*nk + j*nk + (kstop+1);
				czvws +=  +(1.0/Re)*((wcell[index2]-wcell[index1])/(zcell[kstop+1]-zcell[kstop]))*dX[i]*dY[j];
			}
		}
    }

    czws= -czmws + czpws + czvws - czuws;
    
    if(rank != 0)
    {
		MPI_Send(&czws,1,MPI_DOUBLE,0,11,MPI_COMM_WORLD);
		MPI_Send(&czmws,1,MPI_DOUBLE,0,12,MPI_COMM_WORLD);
		MPI_Send(&czpws,1,MPI_DOUBLE,0,13,MPI_COMM_WORLD);
		MPI_Send(&czvws,1,MPI_DOUBLE,0,14,MPI_COMM_WORLD);
		MPI_Send(&czuws,1,MPI_DOUBLE,0,15,MPI_COMM_WORLD);
	}
}


void PostProcess::plotDrag(double ttime,double restart_time,int np,double a,double b,double c)
{
	MPI_Status status;
	
	//double A_x = M_PI*b*c;	//Projected area
	double A_x = M_PI*0.5*0.5;
		
	cdmwstotal = cdmws;
	cdpwstotal = cdpws;
	cdvwstotal = cdvws;
	cduwstotal = cduws;
	cdwstotal  = cdws;	
	
	double temp;
	for(int i=1; i<np; i++)
    {
		MPI_Recv(&temp,1,MPI_DOUBLE,i,1,MPI_COMM_WORLD,&status);
		cdwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,2,MPI_COMM_WORLD,&status);
		cdmwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,3,MPI_COMM_WORLD,&status);
		cdpwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,4,MPI_COMM_WORLD,&status);
		cdvwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,5,MPI_COMM_WORLD,&status);
		cduwstotal += temp;
	}
	
	cdmwstotal /= (0.5*A_x);
	cdpwstotal /= (0.5*A_x);
	cdvwstotal /= (0.5*A_x);
	cduwstotal /= (0.5*A_x);
	cdwstotal /= (0.5*A_x);
		
	ofstream file1;
    file1.open("result/DragWS.dat",ios::app);
    file1 << restart_time+ttime << "\t" <<cdmwstotal << "\t" << cdpwstotal << "\t" << cdvwstotal << "\t" << cduwstotal << "\t" << cdwstotal << endl;
    file1.close();
}


void PostProcess::plotLift(double ttime,double restart_time,int np,double a,double b,double c)
{
	MPI_Status status;
	
	double A_y = M_PI*a*c;	//Projected area
		
	clmwstotal = clmws;
	clpwstotal = clpws;
	clvwstotal = clvws;
	cluwstotal = cluws;
	clwstotal  = clws;	
	
	double temp;
	for(int i=1; i<np; i++)
    {
		MPI_Recv(&temp,1,MPI_DOUBLE,i,6,MPI_COMM_WORLD,&status);
		clwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,7,MPI_COMM_WORLD,&status);
		clmwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,8,MPI_COMM_WORLD,&status);
		clpwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,9,MPI_COMM_WORLD,&status);
		clvwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,10,MPI_COMM_WORLD,&status);
		cluwstotal += temp;
	}
	
	clmwstotal /= (0.5*A_y);
	clpwstotal /= (0.5*A_y);
	clvwstotal /= (0.5*A_y);
	cluwstotal /= (0.5*A_y);
	clwstotal /= (0.5*A_y);
	
	ofstream file1;
    file1.open("result/LiftWS.dat",ios::app);
    file1 << restart_time+ttime << "\t" << clmwstotal << "\t" <<clpwstotal << "\t" << clvwstotal << "\t" << cluwstotal << "\t" << clwstotal << endl;
    file1.close();
}


void PostProcess::plotLateral(double ttime,double restart_time,int np,double a,double b,double c)
{
	MPI_Status status;
	
	//double A_z = M_PI*a*b;	//Projected area
	double A_z = M_PI*0.5*0.5;
		
	czmwstotal = czmws;
	czpwstotal = czpws;
	czvwstotal = czvws;
	czuwstotal = czuws;
	czwstotal  = czws;	
	
	double temp;
	for(int i=1; i<np; i++)
    {
		MPI_Recv(&temp,1,MPI_DOUBLE,i,11,MPI_COMM_WORLD,&status);
		czwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,12,MPI_COMM_WORLD,&status);
		czmwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,13,MPI_COMM_WORLD,&status);
		czpwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,14,MPI_COMM_WORLD,&status);
		czvwstotal += temp;
		MPI_Recv(&temp,1,MPI_DOUBLE,i,15,MPI_COMM_WORLD,&status);
		czuwstotal += temp;
	}
	
	czmwstotal /= (0.5*A_z);
	czpwstotal /= (0.5*A_z);
	czvwstotal /= (0.5*A_z);
	czuwstotal /= (0.5*A_z);
	czwstotal /= (0.5*A_z);
	
	ofstream file1;
    file1.open("result/LateralWS.dat",ios::app);
    file1 << restart_time+ttime << "\t" << czmwstotal << "\t" <<czpwstotal << "\t" << czvwstotal << "\t" << czuwstotal << "\t" << czwstotal << endl;
    file1.close();
}
