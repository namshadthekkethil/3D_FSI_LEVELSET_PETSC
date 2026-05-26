#include "Initialisation.h"

Initialisation::Initialisation()
{

}

Initialisation::Initialisation(int newNi,int newNj,int newNk,int newBCLU,int newBCRU,int newBCBU,int newBCTU,int newBCRRU,int newBCFU,
				int newBCLV,int newBCRV,int newBCBV,int newBCTV,int newBCRRV,int newBCFV,int newBCLW,int newBCRW,int newBCBW,int newBCTW,int newBCRRW,int newBCFW,
				int newBCLP,int newBCRP,int newBCBP,int newBCTP,int newBCRRP,int newBCFP)
{
    ni=newNi;
    nj=newNj;
    nk=newNk;

    BCLU=newBCLU;
    BCRU=newBCRU;
    BCBU=newBCBU;
    BCTU=newBCTU;
    BCRRU=newBCRRU;
    BCFU=newBCFU;

    BCLV=newBCLV;
    BCRV=newBCRV;
    BCBV=newBCBV;
    BCTV=newBCTV;
    BCRRV=newBCRRV;
    BCFV=newBCFV;
    
    BCLW=newBCLW;
    BCRW=newBCRW;
    BCBW=newBCBW;
    BCTW=newBCTW;
    BCRRW=newBCRRW;
    BCFW=newBCFW;

    BCLP=newBCLP;
    BCRP=newBCRP;
    BCBP=newBCBP;
    BCTP=newBCTP;
    BCRRP=newBCRRP;
    BCFP=newBCFP;
}

Initialisation::~Initialisation()
{

}


void Initialisation::getInitial(int hault, Matrix1D &ucell, Matrix1D &vcell, Matrix1D &wcell, Matrix1D &pcell, Matrix1D &zetacell, 
								Matrix1D &ucellold, Matrix1D &vcellold, Matrix1D &wcellold, Matrix1D &zetacellold, 
								Matrix1D &u_body, Matrix1D &v_body, Matrix1D &w_body, double& restart_time)
{
	ucell.resize(ni*nj*nk,0.0);
	vcell.resize(ni*nj*nk,0.0);
	wcell.resize(ni*nj*nk,0.0);
	pcell.resize(ni*nj*nk,0.0);
	zetacell.resize(ni*nj*nk,1.0);
	ucellold.resize(ni*nj*nk,0.0);
	vcellold.resize(ni*nj*nk,0.0);
	wcellold.resize(ni*nj*nk,0.0);
	zetacellold.resize(ni*nj*nk,1.0);
	u_body.resize(ni*nj*nk,0.0);
	v_body.resize(ni*nj*nk,0.0);
	w_body.resize(ni*nj*nk,0.0);
}


void Initialisation::getBoundaryValuesVelocity(Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell,int rank, int np)
{
	int index1, index2;
	for(int j=0; j<nj; j++)
    {
		for(int k=0; k<nk; k++)
		{
			if(rank == 0)
			{
				index1 = 2*nj*nk + j*nk + k;
				index2 = 3*nj*nk + j*nk + k; 
				ucell[index1] = (1-BCLU)*1.+BCLU*ucell[index2];	
				vcell[index1] = (1-BCLV)*0.+BCLV*vcell[index2];
				wcell[index1] = (1-BCLW)*0.+BCLW*wcell[index2];
			}
			
			if(rank == (np-1))
			{
				index1 = (ni-3)*nj*nk + j*nk + k;
				index2 = (ni-4)*nj*nk + j*nk + k;
				ucell[index1] = (1-BCRU)*0.+BCRU*ucell[index2];
				vcell[index1] = (1-BCRV)*0.+BCRV*vcell[index2];
				wcell[index1] = (1-BCRW)*0.+BCRW*wcell[index2];
			}
		}
	}	//left, right
	
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int j=0; j<nj; j++)
		{
			index1 = i*nj*nk + j*nk + 0;
			index2 = i*nj*nk + j*nk + 1;
			ucell[index1] = (1-BCRRU)*0.+BCRRU*ucell[index2];
			vcell[index1] = (1-BCRRV)*0.+BCRRV*vcell[index2];
			wcell[index1] = (1-BCRRW)*0.+BCRRW*wcell[index2];
			
			index1 = i*nj*nk + j*nk + (nk-1);
			index2 = i*nj*nk + j*nk + (nk-2);
			ucell[index1] = (1-BCFU)*0.+BCFU*ucell[index2];
			vcell[index1] = (1-BCFV)*0.+BCFV*vcell[index2];
			wcell[index1] = (1-BCFW)*0.+BCFW*wcell[index2];
		}
	}	//rear, front
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int k=0; k<nk; k++)
		{
			index1 = i*nj*nk + 0*nk + k;
			index2 = i*nj*nk + 1*nk + k;
			ucell[index1] = (1-BCBU)*0.+BCBU*ucell[index2];
			vcell[index1] = (1-BCBV)*0.+BCBV*vcell[index2]; 
			wcell[index1] = (1-BCBW)*0.+BCBW*wcell[index2];
			
			index1 = i*nj*nk + (nj-1)*nk + k;
			index2 = i*nj*nk + (nj-2)*nk + k;
			ucell[index1] = (1-BCTU)*0.+BCTU*ucell[index2];	
			vcell[index1] = (1-BCTV)*0.+BCTV*vcell[index2];
			wcell[index1] = (1-BCTW)*0.+BCTW*wcell[index2]; 
		}
	}	//bottom, top
		
}


void Initialisation::getBoundaryValuesVelocity(Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell,
											   Matrix1D &ueast,Matrix1D &vnorth,Matrix1D &wfront,int rank,int np)
{
	int index1, index2;
	
	for(int j=0; j<nj; j++)
    {
		for(int k=0; k<nk; k++)
		{
			if(rank == 0)
			{
				index1 = 2*nj*nk + j*nk + k;
				index2 = 3*nj*nk + j*nk + k;
				ucell[index1] = (1-BCLU)*1.+BCLU*ucell[index2];	
				vcell[index1] = (1-BCLV)*0.+BCLV*vcell[index2];
				wcell[index1] = (1-BCLW)*0.+BCLW*wcell[index2];
			}
			
			if(rank == (np-1))
			{
				index1 = (ni-3)*nj*nk + j*nk + k;
				index2 = (ni-4)*nj*nk + j*nk + k;
				ucell[index1] = (1-BCRU)*0.+BCRU*ucell[index2];
				vcell[index1] = (1-BCRV)*0.+BCRV*vcell[index2];
				wcell[index1] = (1-BCRW)*0.+BCRW*wcell[index2];
			}
			
		}
	}	//left, right
	
	 
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int j=0; j<nj; j++)
		{
			index1 = i*nj*nk + j*nk + 0;
			index2 = i*nj*nk + j*nk + 1;
			ucell[index1] = (1-BCRRU)*0.+BCRRU*ucell[index2];
			vcell[index1] = (1-BCRRV)*0.+BCRRV*vcell[index2];
			wcell[index1] = (1-BCRRW)*0.+BCRRW*wcell[index2];
			
			index1 = i*nj*nk + j*nk + (nk-1);
			index2 = i*nj*nk + j*nk + (nk-2);
			ucell[index1] = (1-BCFU)*0.+BCFU*ucell[index2];
			vcell[index1] = (1-BCFV)*0.+BCFV*vcell[index2];
			wcell[index1] = (1-BCFW)*0.+BCFW*wcell[index2];
		
		}
	}	//rear, front
	 
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int k=0; k<nk; k++)
		{
			index1 = i*nj*nk + 0*nk + k;
			index2 = i*nj*nk + 1*nk + k;
			ucell[index1] = (1-BCBU)*0.+BCBU*ucell[index2];
			vcell[index1] = (1-BCBV)*0.+BCBV*vcell[index2];
			wcell[index1] = (1-BCBW)*0.+BCBW*wcell[index2];
			
			index1 = i*nj*nk + (nj-1)*nk + k;
			index2 = i*nj*nk + (nj-2)*nk + k;
			ucell[index1] = (1-BCTU)*0.+BCTU*ucell[index2];
			vcell[index1] = (1-BCTV)*0.+BCTV*vcell[index2];
			wcell[index1] = (1-BCTW)*0.+BCTW*wcell[index2];
			
		}
	}	//bottom, top
	
	for(int j=0; j<nj; j++)
	{
		for(int k=0; k<nk; k++)
		{
			if(rank == 0)
			{
				index1 = 2*nj*nk + j*nk + k;
				ueast[index1] = ucell[index1];
			}
				
			if(rank == (np-1))
			{
				index1 = (ni-4)*nj*nk + j*nk + k;
				index2 = (ni-3)*nj*nk + j*nk + k;
				ueast[index1] = ucell[index2];
				ueast[index2] = ucell[index2];
			}	
		}
	}
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int j=0; j<nj; j++)
		{
			index1 = i*nj*nk + j*nk + 0;
			wfront[index1] = wcell[index1];
			
			index1 = i*nj*nk + j*nk + (nk-2);
			index2 = i*nj*nk + j*nk + (nk-1);
			wfront[index1] = wcell[index2];
			wfront[index2] = wcell[index2];
		}
	}
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int k=0; k<nk; k++)
		{
			index1 = i*nj*nk + 0*nk + k;
			vnorth[index1] = vcell[index1];
			
			index1 = i*nj*nk + (nj-2)*nk + k;
			index2 = i*nj*nk + (nj-1)*nk + k;
			vnorth[index1] = vcell[index2];
			vnorth[index2] = vcell[index2];
		}
	}
	
}

void Initialisation::getBoundaryValuesPressure(Matrix1D &pcell,int rank,int np)
{
	int index1, index2;
    for(int j=0; j<nj; j++)
    {
		for(int k=0; k<nk; k++)
		{
			if(rank == 0)
			{
				index1 = 2*nj*nk + j*nk + k;
				index2 = 3*nj*nk + j*nk + k;
				pcell[index1] = BCLP*pcell[index2];
			}
				
			if(rank == (np-1))
			{	
				index1 = (ni-3)*nj*nk + j*nk + k;
				index2 = (ni-4)*nj*nk + j*nk + k;
				pcell[index1] = BCRP*pcell[index2];
			}	
		}
	}	//left, right
	
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int j=0; j<nj; j++)
		{
			index1 = i*nj*nk + j*nk + 0;
			index2 = i*nj*nk + j*nk + 1;
			pcell[index1] = BCRRP*pcell[index2];
			
			index1 = i*nj*nk + j*nk + (nk-1);
			index2 = i*nj*nk + j*nk + (nk-2);
			pcell[index1] = BCFP*pcell[index2];
		}
	}	//rear, front
	
    
    //for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int k=0; k<nk; k++)
		{
			index1 = i*nj*nk + 0*nk + k;
			index2 = i*nj*nk + 1*nk + k;
			pcell[index1] = BCBP*pcell[index2];
			
			index1 = i*nj*nk + (nj-1)*nk + k;
			index2 = i*nj*nk + (nj-2)*nk + k;
			pcell[index1] = BCTP*pcell[index2];
		}
	}	//bottom, top
}


