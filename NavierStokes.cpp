#include "NavierStokes.h"
#include <ctime>
#include "Initialisation.h"

NavierStokes::NavierStokes()
{

}


NavierStokes::NavierStokes(int newFluidCells,int newNi,int newNj,int newNk,int newBCLU,int newBCRU,int newBCBU,int newBCTU,int newBCRRU,int newBCFU,int newBCLV,int newBCRV,int newBCBV,int newBCTV,
                           int newBCRRV,int newBCFV,int newBCLW,int newBCRW,int newBCBW,int newBCTW,int newBCRRW,int newBCFW,int newBCLP,int newBCRP,int newBCBP,int newBCTP,int newBCRRP,int newBCFP,
                           double newDelt, double newDxFinest,double newDyFinest,double newDzFinest,double newRe,double newResidVelPred,double newResidPressure,double newResidMass,int newNiTotal)
{
    fluidcells=newFluidCells;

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

    delt=newDelt;

    dx=newDxFinest;
    dy=newDyFinest;
    dz=newDzFinest;

    Re=newRe;

    residVelPred=newResidVelPred;
    residPressure=newResidPressure;
    residMass=newResidMass;

	ni_total = newNiTotal;
}


NavierStokes::~NavierStokes()
{

}


void NavierStokes::getMassLoop(Matrix1D &xcell,Matrix1D &ycell,Matrix1D &zcell,Matrix1D &dX,Matrix1D &dY,Matrix1D &dZ,Matrix1D &xintface,Matrix1D &yintface,Matrix1D &zintface,
                               Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell,Matrix1D &pcell,Matrix1D &zetacell,Matrix1D &u_body,Matrix1D &v_body,Matrix1D &w_body,
                               Matrix1D &ucellold,Matrix1D &vcellold,Matrix1D &wcellold,double ttime,int start,int end)
{  
	MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
	MPI_Comm_size(MPI_COMM_WORLD, &np);
	MPI_Status status;
	Istart=start; Iend=end;
	int msg_tag=10;
		
	double mass_converge,mass_converge1,mass_converge2,mass_converge3;
	int massloop_count=0;
	int i1,i2,index1;
	Initialisation boundary(ni,nj,nk,BCLU,BCRU,BCBU,BCTU,BCRRU,BCFU,BCLV,BCRV,BCBV,BCTV,BCRRV,BCFV,BCLW,BCRW,BCBW,BCTW,BCRRW,BCFW,BCLP,BCRP,BCBP,BCTP,BCRRP,BCFP);
        
	Matrix1D ueastold,vnorthold,wfrontold;
	Matrix1I ix;
		
	ueastold.resize(ni*nj*nk,0.0);
	vnorthold.resize(ni*nj*nk,0.0);
	wfrontold.resize(ni*nj*nk,0.0);
	
	getInitialValues(xcell,ycell,zcell,xintface,yintface,zintface,zetacell);
	getInitialFaceVelocity(ucell,vcell,wcell,u_body,v_body,w_body);	//checked ueast
	boundary.getBoundaryValuesVelocity(ucell,vcell,wcell,ueast,vnorth,wfront,rank,np);
	FaceVelSync();
	getDiffCoeff(xcell,ycell,zcell,dX,dY,dZ,xintface,yintface,zintface,ucell,vcell,wcell,u_body,v_body,w_body);
	getVelAdvCoeff(dX,dY,dZ);
			    
	int count_ij=0;
	ix.resize(ni*nj*nk,0);
	if(rank != 0)
	{
		MPI_Recv(&count_ij,1,MPI_INT,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
	}
	
	i1 = 0; i2 = ni;
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
				
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
			
				if(zetacell[index1] > 0)
				{
					ix[index1] = count_ij;
					count_ij++;
				} 
				
			}
		}
		
		if( (i == (i2-5)) && (rank != (np-1)) )
			MPI_Send(&count_ij,1,MPI_INT,(rank+1),msg_tag,MPI_COMM_WORLD);
	}
	
	if(rank == (np-1))
		TotalFluidcells = count_ij;
	MPI_Bcast(&TotalFluidcells,1,MPI_INT,(np-1),MPI_COMM_WORLD);	//checked
	
	Mat A;
	MatCreate(PETSC_COMM_WORLD,&A);
	//MatSetSizes(A,PETSC_DECIDE,PETSC_DECIDE,TotalFluidcells,TotalFluidcells);
	MatSetSizes(A,fluidcells,fluidcells,TotalFluidcells,TotalFluidcells);
	MatSetType(A,MATAIJ);
	MatMPIAIJSetPreallocation(A,7,NULL,5,NULL); //first: non-zeros in diagonal, second: non-zeros in off-diagonal
    MatSeqAIJSetPreallocation(A,7,NULL);
    getMatrixPressure(A,zetacell,ix,dX,dY,dZ);
        
    //cout<<"mass loop starts"<<endl;
    mass_converge=1.0;
    
    
    //do
    {
		massloop_count++;
        ueastold=ueast;
        vnorthold=vnorth;
        wfrontold=wfront;
        getVelCoeff(dX,dY,dZ,ucell,vcell,wcell,u_body,v_body,w_body);
        
        U_VelocityPrediction(ucell,zetacell,u_body,ucellold,ix);
        V_VelocityPrediction(vcell,zetacell,v_body,vcellold,ix);
        W_VelocityPrediction(wcell,zetacell,w_body,wcellold,ix);
				
        boundary.getBoundaryValuesVelocity(ucell,vcell,wcell,ueast,vnorth,wfront,rank,np);
		UVWSync(ucell,vcell,wcell);
				
		getInitialFaceVelocity(ucell,vcell,wcell,u_body,v_body,w_body);
		boundary.getBoundaryValuesVelocity(ucell,vcell,wcell,ueast,vnorth,wfront,rank,np);
		FaceVelSync();
		
		//checked
		
		PressureSolver(pcell,A,ix,xcell,ycell,zcell,zetacell,xintface,yintface,zintface,dX,dY,dZ);
		boundary.getBoundaryValuesPressure(pcell,rank,np);
		PressureSync(pcell);
				
		getFaceVelocity(ucell,vcell,wcell,pcell,u_body,v_body,w_body,xcell,ycell,zcell);
		boundary.getBoundaryValuesVelocity(ucell,vcell,wcell,ueast,vnorth,wfront,rank,np);
		FaceVelSync();
		
		mass_converge1=SqNorm(ueast,ueastold);
		mass_converge2=SqNorm(vnorth,vnorthold);
		mass_converge3=SqNorm(wfront,wfrontold);
		mass_converge=max(mass_converge1,mass_converge2);
		mass_converge=max(mass_converge,mass_converge3);
		cout << "Mass error=" << mass_converge << endl;
		
    }
    //while(mass_converge>residMass);
    
    getVelocity(ucell,vcell,wcell,pcell,dX,dY,dZ);
    boundary.getBoundaryValuesVelocity(ucell,vcell,wcell,ueast,vnorth,wfront,rank,np); 
    UVWSync(ucell,vcell,wcell);
    //cout<<"Massloop count= "<<massloop_count<<endl<<endl; 
	
}

void NavierStokes::getInitialValues(Matrix1D &xcell,Matrix1D &ycell,Matrix1D &zcell,Matrix1D &xintface,Matrix1D &yintface,Matrix1D &zintface,Matrix1D &zetacell)
{
	int index;
	int i1,i2;
	
	ueast.resize(ni*nj*nk,0.0);
    vnorth.resize(ni*nj*nk,0.0);
    wfront.resize(ni*nj*nk,0.0);
    coeff1x.resize(ni*nj*nk,0.0);
    coeff2x.resize(ni*nj*nk,0.0);
    coeff1y.resize(ni*nj*nk,0.0);
    coeff2y.resize(ni*nj*nk,0.0);
    coeff1z.resize(ni*nj*nk,0.0);
    coeff2z.resize(ni*nj*nk,0.0);
    signcell.resize(ni*nj*nk,1.0);
    
	
	for(int i=0; i<ni; i++)
	{
		for(int j=0; j<nj; j++)
		{
			for(int k=0; k<nk; k++)
			{
				index = i*nj*nk + j*nk + k;
				
				if(zetacell[index] <= 0)
					signcell[index] = 0.;
			}
		}
	}
	
    //coeff for interpolation of mass flux at face
    i1 = 2; i2 = ni-2;
    if(rank == (np-1))
		i2 = ni-3;
    
    //for(int i=0; i<ni-1; i++)
    for(int i=i1; i<i2; i++)
    {
		for(int j=0; j<nj; j++)
		{
			for(int k=0; k<nk; k++)
			{
				index = i*nj*nk + j*nk + k;
				
				coeff1x[index] = (xcell[i+1]-xintface[index])/(xcell[i+1]-xcell[i]);
				coeff2x[index] = (xintface[index]-xcell[i])/(xcell[i+1]-xcell[i]);
			}
		}
	}
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
    {
		for(int j=0; j<nj-1; j++)
		{
			for(int k=0; k<nk; k++)
			{
				index = i*nj*nk + j*nk + k;	
					
				coeff1y[index] = (ycell[j+1]-yintface[index])/(ycell[j+1]-ycell[j]);
				coeff2y[index] = (yintface[index]-ycell[j])/(ycell[j+1]-ycell[j]);
			}
		}
	}
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
    {
		for(int j=0; j<nj; j++)
		{
			for(int k=0;k<nk-1;k++)
			{
				index = i*nj*nk + j*nk + k;
				
				coeff1z[index] = (zcell[k+1]-zintface[index])/(zcell[k+1]-zcell[k]);
				coeff2z[index] = (zintface[index]-zcell[k])/(zcell[k+1]-zcell[k]);
			}
		}
	}
	
	//checked
}


void NavierStokes::getInitialFaceVelocity(Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell,Matrix1D &u_body,Matrix1D &v_body,Matrix1D &w_body)
{
	int index1, index2;
	int i2;
	
	i2 = ni-2;
	if(rank == (np-1))
		i2 = ni-3;	
	//for(int i=0;i<ni-1;i++)
    for(int i=2; i<i2; i++)
    {
		for(int j=0;j<nj;j++)
		{
			for(int k=0;k<nk;k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+1)*nj*nk + j*nk + k;
				
				//ueast[i][j][k]	= signcell[i][j][k]*signcell[i+1][j][k]*(coeff1x[i][j][k]*ucell[i][j][k] + coeff2x[i][j][k]*ucell[i+1][j][k]) + 
				//				  (1-signcell[i][j][k])*u_body[i][j][k] + signcell[i][j][k]*(1-signcell[i+1][j][k])*u_body[i+1][j][k];
				
				ueast[index1]	= signcell[index1]*signcell[index2]*(coeff1x[index1]*ucell[index1] + coeff2x[index1]*ucell[index2]) + 
								  (1-signcell[index1])*u_body[index1] + signcell[index1]*(1-signcell[index2])*u_body[index2];
			}
		}
	}
	
	//for(int i=0;i<ni;i++)
	for(int i=2; i<ni-2; i++)
    {
		for(int j=0;j<nj-1;j++)
		{
			for(int k=0;k<nk;k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j+1)*nk + k;
				
				//vnorth[i][j][k] = signcell[i][j][k]*signcell[i][j+1][k]*(coeff1y[i][j][k]*vcell[i][j][k] + coeff2y[i][j][k]*vcell[i][j+1][k]) +
				//				  (1-signcell[i][j][k])*v_body[i][j][k] + signcell[i][j][k]*(1-signcell[i][j+1][k])*v_body[i][j+1][k];
				
				vnorth[index1] = signcell[index1]*signcell[index2]*(coeff1y[index1]*vcell[index1] + coeff2y[index1]*vcell[index2]) +
								  (1-signcell[index1])*v_body[index1] + signcell[index1]*(1-signcell[index2])*v_body[index2];
			}
		}
	}
	
	//for(int i=0;i<ni;i++)
	for(int i=2; i<ni-2; i++)
    {
		for(int j=0;j<nj;j++)
		{
			for(int k=0;k<nk-1;k++)
			{	
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k+1);
								  
				//wfront[i][j][k] = signcell[i][j][k]*signcell[i][j][k+1]*(coeff1z[i][j][k]*wcell[i][j][k] + coeff2z[i][j][k]*wcell[i][j][k+1]) +
				//				  (1-signcell[i][j][k])*w_body[i][j][k] + signcell[i][j][k]*(1-signcell[i][j][k+1])*w_body[i][j][k+1];
				
				wfront[index1] = signcell[index1]*signcell[index2]*(coeff1z[index1]*wcell[index1] + coeff2z[index1]*wcell[index2]) +
								  (1-signcell[index1])*w_body[index1] + signcell[index1]*(1-signcell[index2])*w_body[index2];
			}
		}
	}
}


void NavierStokes::getVelAdvCoeff(Matrix1D &dX,Matrix1D &dY,Matrix1D &dZ)
{
    coeff1e.resize(ni*nj*nk,0.0);	coeff2e.resize(ni*nj*nk,0.0);	coeff3e.resize(ni*nj*nk,0.0);	coeff4e.resize(ni*nj*nk,0.0);	coeff5e.resize(ni*nj*nk,0.0);	coeff6e.resize(ni*nj*nk,0.0);	
    coeff1w.resize(ni*nj*nk,0.0);	coeff2w.resize(ni*nj*nk,0.0);	coeff3w.resize(ni*nj*nk,0.0);	coeff4w.resize(ni*nj*nk,0.0);	coeff5w.resize(ni*nj*nk,0.0);	coeff6w.resize(ni*nj*nk,0.0);	
    coeff1n.resize(ni*nj*nk,0.0);	coeff2n.resize(ni*nj*nk,0.0);	coeff3n.resize(ni*nj*nk,0.0);	coeff4n.resize(ni*nj*nk,0.0);	coeff5n.resize(ni*nj*nk,0.0);	coeff6n.resize(ni*nj*nk,0.0);
    coeff1s.resize(ni*nj*nk,0.0);	coeff2s.resize(ni*nj*nk,0.0);	coeff3s.resize(ni*nj*nk,0.0);	coeff4s.resize(ni*nj*nk,0.0);	coeff5s.resize(ni*nj*nk,0.0);	coeff6s.resize(ni*nj*nk,0.0);	
    coeff1f.resize(ni*nj*nk,0.0);	coeff2f.resize(ni*nj*nk,0.0);	coeff3f.resize(ni*nj*nk,0.0);	coeff4f.resize(ni*nj*nk,0.0);	coeff5f.resize(ni*nj*nk,0.0);	coeff6f.resize(ni*nj*nk,0.0);	
    coeff1rr.resize(ni*nj*nk,0.0);	coeff2rr.resize(ni*nj*nk,0.0);	coeff3rr.resize(ni*nj*nk,0.0);	coeff4rr.resize(ni*nj*nk,0.0);	coeff5rr.resize(ni*nj*nk,0.0);	coeff6rr.resize(ni*nj*nk,0.0);	
    	
	
	//QUICK Scheme		
    double dV_D,dV_U,dV_UU;
    double temp1,temp2,temp3;
    //make combined loop
    
    int i1, i2, index1, index2;
    
    i1 = 2; i2 = (ni-2);
    if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
        
    //for(int i=1; i<ni-1; i++)
    for(int i=i1; i<i2; i++)
    {
		for(int j=0; j<nj; j++)
		{
			for(int k=0; k<nk; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				//east
				if( (rank == (np-1)) && (i==(ni-4)) )
				{
					coeff1e[index1] = 1.0;
					coeff2e[index1] = 0.0;
					coeff3e[index1] = 0.0;
					
					coeff4e[index1] = 0.0;
					coeff5e[index1] = 1.0;
					coeff6e[index1] = 0.0;
				}
				
				else
				{
					dV_D=dX[i+1]*dY[j]*dZ[k]; dV_U=dX[i]*dY[j]*dZ[k]; dV_UU=dX[i-1]*dY[j]*dZ[k];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					index2 = (i+1)*nj*nk + j*nk + k;
					coeff1e[index1]= signcell[index1]*(signcell[index2]*temp1 + (1-signcell[index2]));
					coeff2e[index1]= signcell[index1]*signcell[index2]*temp2;
					coeff3e[index1]= signcell[index1]*signcell[index2]*temp3;
				
					dV_D=dX[i]*dY[j]*dZ[k]; dV_U=dX[i+1]*dY[j]*dZ[k]; dV_UU=dX[i+2]*dY[j]*dZ[k];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					coeff4e[index1]= signcell[index1]*signcell[index2]*temp1;
					coeff5e[index1]= signcell[index1]*(signcell[index2]*temp2 + (1-signcell[index2]));
					coeff6e[index1]= signcell[index1]*signcell[index2]*temp3;
				}
				
				//west
				if((rank == 0) && (i==3))
				{
					coeff1w[index1]=0.;
					coeff2w[index1]=1.0;
					coeff3w[index1]=0.;
					
					coeff4w[index1]=1.0;
					coeff5w[index1]=0.;
					coeff6w[index1]=0.;
				}
				
				else
				{
					dV_D=dX[i]*dY[j]*dZ[k];	dV_U=dX[i-1]*dY[j]*dZ[k];	dV_UU=dX[i-2]*dY[j]*dZ[k];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					index2 = (i-1)*nj*nk + j*nk + k;
					coeff1w[index1]= signcell[index1]*signcell[index2]*temp1;
					coeff2w[index1]= signcell[index1]*(signcell[index2]*temp2 + (1-signcell[index2]));
					coeff3w[index1]= signcell[index1]*signcell[index2]*temp3;
				
					dV_D=dX[i-1]*dY[j]*dZ[k]; dV_U=dX[i]*dY[j]*dZ[k];	dV_UU=dX[i+1]*dY[j]*dZ[k];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					coeff4w[index1]= signcell[index1]*(signcell[index2]*temp1 + (1-signcell[index2]));
					coeff5w[index1]= signcell[index1]*signcell[index2]*temp2;
					coeff6w[index1]= signcell[index1]*signcell[index2]*temp3;
				}
			}
		}
	}
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=0; k<nk; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				//north
				if(j==(nj-2))
				{
					coeff1n[index1]=1.0;
					coeff2n[index1]=0.;
					coeff3n[index1]=0.;
					
					coeff4n[index1]=0.;
					coeff5n[index1]=1.0;
					coeff6n[index1]=0.;
				}
				else
				{
					dV_D=dY[j+1]*dX[i]*dZ[k];	dV_U=dY[j]*dX[i]*dZ[k];		dV_UU=dY[j-1]*dX[i]*dZ[k];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					index2 = i*nj*nk + (j+1)*nk + k;
					coeff1n[index1]= signcell[index1]*(signcell[index2]*temp1 + (1-signcell[index2]));
					coeff2n[index1]= signcell[index1]*signcell[index2]*temp2;
					coeff3n[index1]= signcell[index1]*signcell[index2]*temp3;
				
					dV_D=dY[j]*dX[i]*dZ[k];		dV_U=dY[j+1]*dX[i]*dZ[k];	dV_UU=dY[j+2]*dX[i]*dZ[k];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					coeff4n[index1]= signcell[index1]*signcell[index2]*temp1;
					coeff5n[index1]= signcell[index1]*(signcell[index2]*temp2 + (1-signcell[index2]));
					coeff6n[index1]= signcell[index1]*signcell[index2]*temp3;
				}
				
				//south
				if(j==1)
				{
					coeff1s[index1]=0.;
					coeff2s[index1]=1.0;
					coeff3s[index1]=0.;
					
					coeff4s[index1]=1.0;
					coeff5s[index1]=0.;
					coeff6s[index1]=0.;
				}
				else
				{
					dV_D=dY[j]*dX[i]*dZ[k];		dV_U=dY[j-1]*dX[i]*dZ[k];	dV_UU=dY[j-2]*dX[i]*dZ[k];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					index2 = i*nj*nk + (j-1)*nk + k;
					coeff1s[index1]= signcell[index1]*signcell[index2]*temp1;
					coeff2s[index1]= signcell[index1]*(signcell[index2]*temp2 + (1-signcell[index2]));
					coeff3s[index1]= signcell[index1]*signcell[index2]*temp3;
				
					dV_D=dY[j-1]*dX[i]*dZ[k];	dV_U=dY[j]*dX[i]*dZ[k];		dV_UU=dY[j+1]*dX[i]*dZ[k];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					coeff4s[index1]= signcell[index1]*(signcell[index2]*temp1 + (1-signcell[index2]));
					coeff5s[index1]= signcell[index1]*signcell[index2]*temp2;
					coeff6s[index1]= signcell[index1]*signcell[index2]*temp3;
				}
			}
		}
	}
	
	
    //for(int i=0; i<ni; i++)
    for(int i=2; i<ni-2; i++)
    {
        for(int j=0; j<nj; j++)
        {
           for(int k=1; k<nk-1; k++)
           {
				index1 = i*nj*nk + j*nk + k;
			
				//front
				if(k==(nk-2))
				{
					coeff1f[index1]=1.0;
					coeff2f[index1]=0.0;
					coeff3f[index1]=0.0;
					
					coeff4f[index1]=0.;
					coeff5f[index1]=1.0;
					coeff6f[index1]=0.;
				}
				else
				{
					dV_D=dZ[k+1]*dX[i]*dY[j];	dV_U=dZ[k]*dX[i]*dY[j]; dV_UU=dZ[k-1]*dX[i]*dY[j];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					index2 = i*nj*nk + j*nk + k+1;
					coeff1f[index1]= signcell[index1]*(signcell[index2]*temp1 + (1-signcell[index2]));
					coeff2f[index1]= signcell[index1]*signcell[index2]*temp2;
					coeff3f[index1]= signcell[index1]*signcell[index2]*temp3;
				
					dV_D=dZ[k]*dX[i]*dY[j];		dV_U=dZ[k+1]*dX[i]*dY[j];	dV_UU=dZ[k+2]*dX[i]*dY[j];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					coeff4f[index1]= signcell[index1]*signcell[index2]*temp1;
					coeff5f[index1]= signcell[index1]*(signcell[index2]*temp2 + (1-signcell[index2]));
					coeff6f[index1]= signcell[index1]*signcell[index2]*temp3;
				}
				
				//rear
				if(k==1)
				{
					coeff1rr[index1]=0.;
					coeff2rr[index1]=1.0;
					coeff3rr[index1]=0.;
					
					coeff4rr[index1]=1.0;
					coeff5rr[index1]=0.;
					coeff6rr[index1]=0.;
				}
				else
				{
					dV_D=dZ[k]*dX[i]*dY[j];		dV_U=dZ[k-1]*dX[i]*dY[j];	dV_UU=dZ[k-2]*dX[i]*dY[j];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					index2 = i*nj*nk + j*nk + k-1;
					coeff1rr[index1]= signcell[index1]*signcell[index2]*temp1;
					coeff2rr[index1]= signcell[index1]*(signcell[index2]*temp2 + (1-signcell[index2]));
					coeff3rr[index1]= signcell[index1]*signcell[index2]*temp3;
				
					dV_D=dZ[k-1]*dX[i]*dY[j];	dV_U=dZ[k]*dX[i]*dY[j];		dV_UU=dZ[k+1]*dX[i]*dY[j];
					temp1= dV_U*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_D+2*dV_U+dV_UU));
					temp2= dV_D*(2*dV_U+dV_UU)/((dV_D+dV_U)*(dV_U+dV_UU));
					temp3= -dV_D*dV_U/((dV_U+dV_UU)*(dV_D+2*dV_U+dV_UU));
					
					coeff4rr[index1]= signcell[index1]*(signcell[index2]*temp1 + (1-signcell[index2]));
					coeff5rr[index1]= signcell[index1]*signcell[index2]*temp2;
					coeff6rr[index1]= signcell[index1]*signcell[index2]*temp3;
				}
			}
        }
    }
	
}


void NavierStokes::getVelCoeff(Matrix1D &dX,Matrix1D &dY,Matrix1D &dZ,Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell,Matrix1D &u_body,Matrix1D &v_body,Matrix1D &w_body)
{
	////recheck coeff values with ueast[i-1] term: W,P,WW
	
	AdvE.resize(ni*nj*nk,0.0);    AdvW.resize(ni*nj*nk,0.0);  AdvN.resize(ni*nj*nk,0.0);  AdvS.resize(ni*nj*nk,0.0); 
	AdvRR.resize(ni*nj*nk,0.0);   AdvF.resize(ni*nj*nk,0.0);  AdvP.resize(ni*nj*nk,0.0);
	AdvEE.resize(ni*nj*nk,0.0);   AdvWW.resize(ni*nj*nk,0.0); AdvNN.resize(ni*nj*nk,0.0); AdvSS.resize(ni*nj*nk,0.0); 
	AdvRRR.resize(ni*nj*nk,0.0);  AdvFF.resize(ni*nj*nk,0.0);
	AdvRhsX.resize(ni*nj*nk,0.0); AdvRhsY.resize(ni*nj*nk,0.0); AdvRhsZ.resize(ni*nj*nk,0.0); 
	
	int index1, index2, index3;
	int i1,i2;
	
	i1 = 2; i2 = ni-2;
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;	
	//term is -Adv. Thus e face coeff are negative and w face are positive
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				AdvE[index1]  += -signcell[index1]*(max(ueast[index1],0)*coeff1e[index1]+min(ueast[index1],0)*coeff5e[index1])*dY[j]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvW[index1]  += -signcell[index1]*(max(ueast[index1],0)*coeff3e[index1])*dY[j]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvP[index1]  += -signcell[index1]*(max(ueast[index1],0)*coeff2e[index1]+min(ueast[index1],0)*coeff4e[index1])*dY[j]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvEE[index1] += -signcell[index1]*(min(ueast[index1],0)*coeff6e[index1])*dY[j]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				
				index2 = (i-1)*nj*nk + j*nk + k;			
				AdvE[index1]  += signcell[index1]*(min(ueast[index2],0)*coeff6w[index1])*dY[j]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvW[index1]  += signcell[index1]*(max(ueast[index2],0)*coeff2w[index1]+min(ueast[index2],0)*coeff4w[index1])*dY[j]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvP[index1]  += signcell[index1]*(max(ueast[index2],0)*coeff1w[index1]+min(ueast[index2],0)*coeff5w[index1])*dY[j]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvWW[index1] += signcell[index1]*(max(ueast[index2],0)*coeff3w[index1])*dY[j]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
							
				AdvN[index1]  += -signcell[index1]*(max(vnorth[index1],0)*coeff1n[index1]+min(vnorth[index1],0)*coeff5n[index1])*dX[i]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvS[index1]  += -signcell[index1]*(max(vnorth[index1],0)*coeff3n[index1])*dX[i]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvP[index1]  += -signcell[index1]*(max(vnorth[index1],0)*coeff2n[index1]+min(vnorth[index1],0)*coeff4n[index1])*dX[i]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvNN[index1] += -signcell[index1]*(min(vnorth[index1],0)*coeff6n[index1])*dX[i]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				
				index2 = i*nj*nk + (j-1)*nk + k;
				AdvN[index1]  += signcell[index1]*(min(vnorth[index2],0)*coeff6s[index1])*dX[i]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvS[index1]  += signcell[index1]*(max(vnorth[index2],0)*coeff2s[index1]+min(vnorth[index2],0)*coeff4s[index1])*dX[i]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]); 
				AdvP[index1]  += signcell[index1]*(max(vnorth[index2],0)*coeff1s[index1]+min(vnorth[index2],0)*coeff5s[index1])*dX[i]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvSS[index1] += signcell[index1]*(max(vnorth[index2],0)*coeff3s[index1])*dX[i]*dZ[k]*delt/(dX[i]*dY[j]*dZ[k]);
			
				AdvF[index1]  += -signcell[index1]*(max(wfront[index1],0)*coeff1f[index1]+min(wfront[index1],0)*coeff5f[index1])*dX[i]*dY[j]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvRR[index1] += -signcell[index1]*(max(wfront[index1],0)*coeff3f[index1])*dX[i]*dY[j]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvP[index1]  += -signcell[index1]*(max(wfront[index1],0)*coeff2f[index1]+min(wfront[index1],0)*coeff4f[index1])*dX[i]*dY[j]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvFF[index1] += -signcell[index1]*(min(wfront[index1],0)*coeff6f[index1])*dX[i]*dY[j]*delt/(dX[i]*dY[j]*dZ[k]);
				
				index2 = i*nj*nk + j*nk + (k-1);
				AdvF[index1]   += signcell[index1]*(min(wfront[index2],0)*coeff6rr[index1])*dX[i]*dY[j]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvRR[index1]  += signcell[index1]*(max(wfront[index2],0)*coeff2rr[index1]+min(wfront[index2],0)*coeff4rr[index1])*dX[i]*dY[j]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvP[index1]   += signcell[index1]*(max(wfront[index2],0)*coeff1rr[index1]+min(wfront[index2],0)*coeff5rr[index1])*dX[i]*dY[j]*delt/(dX[i]*dY[j]*dZ[k]);
				AdvRRR[index1] += signcell[index1]*(max(wfront[index2],0)*coeff3rr[index1])*dX[i]*dY[j]*delt/(dX[i]*dY[j]*dZ[k]);
			
			}
		}
	}
	
	
	for(int j=0; j<nj; j++)
	{
		for(int k=0; k<nk; k++)
		{
			if(rank == 0)
			{
				
				index1 = 3*nj*nk + j*nk + k;
				index2 = 4*nj*nk + j*nk + k;
				index3 = 2*nj*nk + j*nk + k;
				
				AdvRhsX[index1]    += -AdvW[index1]*ucell[index3]*(1-BCLU);
				AdvRhsX[index2]    += -AdvWW[index2]*ucell[index3]*(1-BCLU);
				
				AdvRhsY[index1]    += -AdvW[index1]*vcell[index3]*(1-BCLV);
				AdvRhsY[index2]    += -AdvWW[index2]*vcell[index3]*(1-BCLV);
				
				AdvRhsZ[index1]    += -AdvW[index1]*wcell[index3]*(1-BCLW);
				AdvRhsZ[index2]    += -AdvWW[index2]*wcell[index3]*(1-BCLW);
			}
			
			if(rank == (np-1))
			{
				index1 = (ni-4)*nj*nk + j*nk + k;
				index2 = (ni-5)*nj*nk + j*nk + k;
				index3 = (ni-3)*nj*nk + j*nk + k;
				
				AdvRhsX[index1] += -AdvE[index1]*ucell[index3]*(1-BCRU);
				AdvRhsX[index2] += -AdvEE[index2]*ucell[index3]*(1-BCRU);
					
				AdvRhsY[index1] += -AdvE[index1]*vcell[index3]*(1-BCRV);
				AdvRhsY[index2] += -AdvEE[index2]*vcell[index3]*(1-BCRV);
						
				AdvRhsZ[index1] += -AdvE[index1]*wcell[index3]*(1-BCRW);
				AdvRhsZ[index2] += -AdvEE[index2]*wcell[index3]*(1-BCRW);
			}
		}
	}
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int k=0; k<nk; k++)
		{
			index1 = i*nj*nk + 1*nk + k;
			index2 = i*nj*nk + 2*nk + k;
			index3 = i*nj*nk + 0*nk + k;
			
			AdvRhsX[index1]    += -AdvS[index1]*ucell[index3]*(1-BCBU);
			AdvRhsX[index2]    += -AdvSS[index2]*ucell[index3]*(1-BCBU);
			AdvRhsY[index1]    += -AdvS[index1]*vcell[index3]*(1-BCBV);
			AdvRhsY[index2]    += -AdvSS[index2]*vcell[index3]*(1-BCBV);
			AdvRhsZ[index1]    += -AdvS[index1]*wcell[index3]*(1-BCBW);
			AdvRhsZ[index2]    += -AdvSS[index2]*wcell[index3]*(1-BCBW);
			
			index1 = i*nj*nk + (nj-2)*nk + k;
			index2 = i*nj*nk + (nj-3)*nk + k;
			index3 = i*nj*nk + (nj-1)*nk + k;
			
			AdvRhsX[index1] += -AdvN[index1]*ucell[index3]*(1-BCTU);
			AdvRhsX[index2] += -AdvNN[index2]*ucell[index3]*(1-BCTU);
			AdvRhsY[index1] += -AdvN[index1]*vcell[index3]*(1-BCTV);
			AdvRhsY[index2] += -AdvNN[index2]*vcell[index3]*(1-BCTV);
			AdvRhsZ[index1] += -AdvN[index1]*wcell[index3]*(1-BCTW);
			AdvRhsZ[index2] += -AdvNN[index2]*wcell[index3]*(1-BCTW);
		}
	}
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int j=0; j<nj; j++)
		{
			index1 = i*nj*nk + j*nk + 1;
			index2 = i*nj*nk + j*nk + 2;
			index3 = i*nj*nk + j*nk + 0;
			
			AdvRhsX[index1]    += -AdvRR[index1]*ucell[index3]*(1-BCRRU);
			AdvRhsX[index2]    += -AdvRRR[index2]*ucell[index3]*(1-BCRRU);
			AdvRhsY[index1]    += -AdvRR[index1]*vcell[index3]*(1-BCRRV);
			AdvRhsY[index2]    += -AdvRRR[index2]*vcell[index3]*(1-BCRRV);
			AdvRhsZ[index1]    += -AdvRR[index1]*wcell[index3]*(1-BCRRW);
			AdvRhsZ[index2]    += -AdvRRR[index2]*wcell[index3]*(1-BCRRW);
			
			index1 = i*nj*nk + j*nk + (nk-2);
			index2 = i*nj*nk + j*nk + (nk-3);
			index3 = i*nj*nk + j*nk + (nk-1);
			
			AdvRhsX[index1] += -AdvF[index1]*ucell[index3]*(1-BCFU);
			AdvRhsX[index2] += -AdvFF[index2]*ucell[index3]*(1-BCFU);
			AdvRhsY[index1] += -AdvF[index1]*vcell[index3]*(1-BCFV);
			AdvRhsY[index2] += -AdvFF[index2]*vcell[index3]*(1-BCFV);
			AdvRhsZ[index1] += -AdvF[index1]*wcell[index3]*(1-BCFW);
			AdvRhsZ[index2] += -AdvFF[index2]*wcell[index3]*(1-BCFW);
			
		}
	}
	
	//body velocity: assuming body is not at the boundary
	i1 = 2; i2 = ni-2;
	if(rank == 0)
		i1 = 5;
	if(rank == (np-1))
		i2 = ni-8;	
	for(int i=i1; i<i2; i++)
	{
		for(int j=3; j<nj-6; j++)
		{
			for(int k=3; k<nk-6; k++)
			{
				index1 = i*nj*nk +j*nk + k;
				index2 = (i-1)*nj*nk +j*nk + k;
				index3 = (i-2)*nj*nk +j*nk + k;
				
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index2])*AdvW[index1]*u_body[index2];
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index3])*AdvWW[index1]*u_body[index3];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index2])*AdvW[index1]*v_body[index2];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index3])*AdvWW[index1]*v_body[index3];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*AdvW[index1]*w_body[index2];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index3])*AdvWW[index1]*w_body[index3];
				
				index2 = (i+1)*nj*nk +j*nk + k;
				index3 = (i+2)*nj*nk +j*nk + k;
				
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index2])*AdvE[index1]*u_body[index2];
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index3])*AdvEE[index1]*u_body[index3];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index2])*AdvE[index1]*v_body[index2];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index3])*AdvEE[index1]*v_body[index3];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*AdvE[index1]*w_body[index2];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index3])*AdvEE[index1]*w_body[index3];
				
				index2 = i*nj*nk + (j-1)*nk + k;
				index3 = i*nj*nk + (j-2)*nk + k;
				
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index2])*AdvS[index1]*u_body[index2];
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index3])*AdvSS[index1]*u_body[index3];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index2])*AdvS[index1]*v_body[index2];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index3])*AdvSS[index1]*v_body[index3];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*AdvS[index1]*w_body[index2];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index3])*AdvSS[index1]*w_body[index3];
				
				index2 = i*nj*nk + (j+1)*nk + k;
				index3 = i*nj*nk + (j+2)*nk + k;
				
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index2])*AdvN[index1]*u_body[index2];
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index3])*AdvNN[index1]*u_body[index3];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index2])*AdvN[index1]*v_body[index2];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index3])*AdvNN[index1]*v_body[index3];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*AdvN[index1]*w_body[index2];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index3])*AdvNN[index1]*w_body[index3];
				
				index2 = i*nj*nk + j*nk + (k-1);
				index3 = i*nj*nk + j*nk + (k-2);
				
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index2])*AdvRR[index1]*u_body[index2];
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index3])*AdvRRR[index1]*u_body[index3];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index2])*AdvRR[index1]*v_body[index2];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index3])*AdvRRR[index1]*v_body[index3];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*AdvRR[index1]*w_body[index2];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index3])*AdvRRR[index1]*w_body[index3];
				
				index2 = i*nj*nk + j*nk + (k+1);
				index3 = i*nj*nk + j*nk + (k+2);
				
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index2])*AdvF[index1]*u_body[index2];
				AdvRhsX[index1] += -signcell[index1]*(1-signcell[index3])*AdvFF[index1]*u_body[index3];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index2])*AdvF[index1]*v_body[index2];
				AdvRhsY[index1] += -signcell[index1]*(1-signcell[index3])*AdvFF[index1]*v_body[index3];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*AdvF[index1]*w_body[index2];
				AdvRhsZ[index1] += -signcell[index1]*(1-signcell[index3])*AdvFF[index1]*w_body[index3];
			}
		}
	}
}


void NavierStokes::getDiffCoeff(Matrix1D &xcell,Matrix1D &ycell,Matrix1D &zcell,Matrix1D &dX,Matrix1D &dY,Matrix1D &dZ,Matrix1D &xintface,Matrix1D &yintface,Matrix1D &zintface,Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell,Matrix1D &u_body,Matrix1D &v_body,Matrix1D &w_body)
{
    
    DiffE.resize(ni*nj*nk,0.0); 
    DiffW.resize(ni*nj*nk,0.0); 	
    DiffN.resize(ni*nj*nk,0.0);  
    DiffS.resize(ni*nj*nk,0.0); 
    DiffF.resize(ni*nj*nk,0.0); 
    DiffRR.resize(ni*nj*nk,0.0); 
    DiffP.resize(ni*nj*nk,0.0); 	
    DiffRhsX.resize(ni*nj*nk,0.0);  
    DiffRhsY.resize(ni*nj*nk,0.0); 
    DiffRhsZ.resize(ni*nj*nk,0.0); 
    	
	
	double denom;
	int index1, index2;
	int i1, i2;
	
	i1=2; i2 = ni-2;
	if(rank == 0)
		i1=3;
	if(rank == (np-1))
		i2 = ni-3;	
	
	//east and west
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+1)*nj*nk + j*nk + k;
				
				//denom = xcell[i+1]*signcell[i+1][j][k] + xintface[i][j][k]*(1-signcell[i+1][j][k]) - 
				//		xcell[i]*signcell[i][j][k] - xintface[i][j][k]*(1-signcell[i][j][k]);
				denom = xcell[i+1]*signcell[index2] + xintface[index1]*(1-signcell[index2]) - 
						xcell[i]*signcell[index1] - xintface[index1]*(1-signcell[index1]);
						
				if(denom > 0.0001)
					DiffE[index1] = dY[j]*dZ[k]/denom;
				else
					DiffE[index1] = dY[j]*dZ[k]/0.0001;
					
				index2 = (i-1)*nj*nk + j*nk + k;
				//denom = xcell[i]*signcell[i][j][k] + xintface[i-1][j][k]*(1-signcell[i][j][k]) -
				//		xcell[i-1]*signcell[i-1][j][k] - xintface[i-1][j][k]*(1-signcell[i-1][j][k]);
				denom = xcell[i]*signcell[index1] + xintface[index2]*(1-signcell[index1]) -
						xcell[i-1]*signcell[index2] - xintface[index2]*(1-signcell[index2]);
					
				if(denom > 0.0001)
					DiffW[index1] = dY[j]*dZ[k]/denom;
				else
					DiffW[index1] = dY[j]*dZ[k]/0.0001;
									
				DiffE[index1] *= delt/(Re*dX[i]*dY[j]*dZ[k]);
				DiffW[index1] *= delt/(Re*dX[i]*dY[j]*dZ[k]);
					
				DiffP[index1] += -DiffE[index1] - DiffW[index1];	
				
				if(rank == (np-1))
				{
					//if(i==(ni-2))
					if(i==(ni-4))
					{
						index2 = (ni-3)*nj*nk + j*nk + k;
						
						DiffRhsX[index1] += -DiffE[index1]*ucell[index2]*(1-BCRU);
						DiffRhsY[index1] += -DiffE[index1]*vcell[index2]*(1-BCRV);
						DiffRhsZ[index1] += -DiffE[index1]*wcell[index2]*(1-BCRW);
					}
				}
				
				if(rank == 0)
				{
					//if(i==1)
					if(i == 3)
					{
						index2 = 2*nj*nk + j*nk + k;
						
						DiffRhsX[index1] += -DiffW[index1]*ucell[index2]*(1-BCLU);		
						DiffRhsY[index1] += -DiffW[index1]*vcell[index2]*(1-BCLV);
						DiffRhsZ[index1] += -DiffW[index1]*wcell[index2]*(1-BCLW);
					}
				}
				
				index2 = (i+1)*nj*nk + j*nk + k;
				DiffRhsX[index1] += -signcell[index1]*(1-signcell[index2])*DiffE[index1]*u_body[index2];
				DiffRhsY[index1] += -signcell[index1]*(1-signcell[index2])*DiffE[index1]*v_body[index2];
				DiffRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*DiffE[index1]*w_body[index2];
				
				index2 = (i-1)*nj*nk + j*nk + k;
				DiffRhsX[index1] += -signcell[index1]*(1-signcell[index2])*DiffW[index1]*u_body[index2];
				DiffRhsY[index1] += -signcell[index1]*(1-signcell[index2])*DiffW[index1]*v_body[index2];
				DiffRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*DiffW[index1]*w_body[index2];
								
			}
		}
	}
	
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
								
				index2 = i*nj*nk + (j+1)*nk + k; 				
				denom = ycell[j+1]*signcell[index2] + yintface[index1]*(1-signcell[index2]) -
						ycell[j]*signcell[index1] - yintface[index1]*(1-signcell[index1]);
				
				if(denom > 0.0001)
					DiffN[index1] = dX[i]*dZ[k]/denom;
				else
					DiffN[index1] = dX[i]*dZ[k]/0.0001;	
					
				index2 = i*nj*nk + (j-1)*nk + k;	
				denom = ycell[j]*signcell[index1] + yintface[index2]*(1-signcell[index1]) -
						ycell[j-1]*signcell[index2] - yintface[index2]*(1-signcell[index2]);
				
				if(denom > 0.0001)
					DiffS[index1] = dX[i]*dZ[k]/denom;
				else
					DiffS[index1] = dX[i]*dZ[k]/0.0001;
									
				DiffN[index1] *= delt/(Re*dX[i]*dY[j]*dZ[k]);
				DiffS[index1] *= delt/(Re*dX[i]*dY[j]*dZ[k]);
					
				DiffP[index1] += -DiffN[index1] - DiffS[index1];
				
				if(j==(nj-2))
				{
					index2 = i*nj*nk + (nj-1)*nk + k;
					DiffRhsX[index1] += -DiffN[index1]*ucell[index2]*(1-BCTU);
					DiffRhsY[index1] += -DiffN[index1]*vcell[index2]*(1-BCTV);
					DiffRhsZ[index1] += -DiffN[index1]*wcell[index2]*(1-BCTW);
				}
				if(j==1)
				{
					index2 = i*nj*nk + 0*nk + k;
					DiffRhsX[index1] += -DiffS[index1]*ucell[index2]*(1-BCBU);
					DiffRhsY[index1] += -DiffS[index1]*vcell[index2]*(1-BCBV);
					DiffRhsZ[index1] += -DiffS[index1]*wcell[index2]*(1-BCBW);
				}
				
				index2 = i*nj*nk + (j+1)*nk + k; 
				DiffRhsX[index1] += -signcell[index1]*(1-signcell[index2])*DiffN[index1]*u_body[index2];
				DiffRhsY[index1] += -signcell[index1]*(1-signcell[index2])*DiffN[index1]*v_body[index2];
				DiffRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*DiffN[index1]*w_body[index2];
				
				index2 = i*nj*nk + (j-1)*nk + k;
				DiffRhsX[index1] += -signcell[index1]*(1-signcell[index2])*DiffS[index1]*u_body[index2];
				DiffRhsY[index1] += -signcell[index1]*(1-signcell[index2])*DiffS[index1]*v_body[index2];
				DiffRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*DiffS[index1]*w_body[index2];
								
			}
		}
	}
	
	
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
								
				index2 = i*nj*nk + j*nk + (k+1);
				denom = zcell[k+1]*signcell[index2] + zintface[index1]*(1-signcell[index2]) -
						zcell[k]*signcell[index1] + zintface[index1]*(1-signcell[index1]);
						
				if(denom > 0.0001)
					DiffF[index1] = dX[i]*dY[j]/denom;
				else
					DiffF[index1] = dX[i]*dY[j]/0.0001;
				
				index2 = i*nj*nk + j*nk + (k-1);
				denom = zcell[k]*signcell[index1] + zintface[index2]*(1-signcell[index1]) -
						zcell[k-1]*signcell[index2] - zintface[index2]*(1-signcell[index2]);
						
				if(denom > 0.0001)
					DiffRR[index1] = dX[i]*dY[j]/denom;
				else
					DiffRR[index1] = dX[i]*dY[j]/0.0001;	
					
				DiffF[index1] *= delt/(Re*dX[i]*dY[j]*dZ[k]);
				DiffRR[index1] *= delt/(Re*dX[i]*dY[j]*dZ[k]);	
					
				DiffP[index1] += -DiffF[index1] - DiffRR[index1];	
				
				if(k==(nk-2))
				{
					index2 = i*nj*nk + j*nk + (nk-1);
					DiffRhsX[index1] += -DiffF[index1]*ucell[index2]*(1-BCFU);
					DiffRhsY[index1] += -DiffF[index1]*vcell[index2]*(1-BCFV);
					DiffRhsZ[index1] += -DiffF[index1]*wcell[index2]*(1-BCFW);
				}
								
				if(k==1)
				{
					index2 = i*nj*nk + j*nk + 0;						
					DiffRhsX[index1] += -DiffRR[index1]*ucell[index2]*(1-BCRRU);
					DiffRhsY[index1] += -DiffRR[index1]*vcell[index2]*(1-BCRRV);
					DiffRhsZ[index1] += -DiffRR[index1]*wcell[index2]*(1-BCRRW);
				}
				
				index2 = i*nj*nk + j*nk + (k+1);
				DiffRhsX[index1] += -signcell[index1]*(1-signcell[index2])*DiffF[index1]*u_body[index2];		
				DiffRhsY[index1] += -signcell[index1]*(1-signcell[index2])*DiffF[index1]*v_body[index2];
				DiffRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*DiffF[index1]*w_body[index2];
			
				index2 = i*nj*nk + j*nk + (k-1);
				DiffRhsX[index1] += -signcell[index1]*(1-signcell[index2])*DiffRR[index1]*u_body[index2];
				DiffRhsY[index1] += -signcell[index1]*(1-signcell[index2])*DiffRR[index1]*v_body[index2];
				DiffRhsZ[index1] += -signcell[index1]*(1-signcell[index2])*DiffRR[index1]*w_body[index2];
						
			}
		}
	}
		
}

void NavierStokes::U_VelocityPrediction(Matrix1D &ucell,Matrix1D &zetacell,Matrix1D &u_body,Matrix1D &ucellold,Matrix1I &ix)
{
	timespec before, after, time_diff;
    double time_s;
    
    int i1,i2,index1,index2;
    double temp;
    int its;
    
    get_time(&before);
    Mat A;
	MatCreate(PETSC_COMM_WORLD,&A);
	MatSetSizes(A,fluidcells,fluidcells,TotalFluidcells,TotalFluidcells);
	MatSetType(A,MATAIJ);
	MatMPIAIJSetPreallocation(A,13,NULL,10,NULL); //first: non-zeros in diagonal, second: non-zeros in off-diagonal
    MatSeqAIJSetPreallocation(A,13,NULL);
    
    Vec b,x;
    VecCreate(PETSC_COMM_WORLD,&b);
    VecSetSizes(b,fluidcells,TotalFluidcells);
    VecSetType(b,VECMPI);
    VecDuplicate(b,&x);
    
    i1 = 2; i2 = ni-2;
    if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
		
	//P
    for(int i=i1; i<i2; i++)
    {
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				if(zetacell[index1]>0)
				{
                   temp = AdvP[index1] + DiffP[index1]-1.0;
                   
				   if((rank == 0) && (i==3))
						temp += (AdvW[index1] + DiffW[index1])*BCLU;
					
					if((rank == (np-1)) && (i==(ni-4)))
						temp += (AdvE[index1] + DiffE[index1])*BCRU;
					
					if(j==1)
						temp += (AdvS[index1] + DiffS[index1])*BCBU;
					
					if(j==(nj-2))
						temp += (AdvN[index1] + DiffN[index1])*BCTU;
					
					if(k==1)
						temp += (AdvRR[index1] + DiffRR[index1])*BCRRU;
					
					if(k==(nk-2))
						temp += (AdvF[index1] + DiffF[index1])*BCFU;
					
					MatSetValues(A,1,&ix[index1],1,&ix[index1],&temp,INSERT_VALUES);
					
				}
			}
		}
	}
   
	
    //West
	if(rank == 0)
		i1 = 4; 
	
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i-1)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvW[index1] + DiffW[index1];
                    								
					if((rank  == 0) && (i==4))
						temp += AdvWW[index1]*BCLU;
						
					MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	
	//E
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-4;
			
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+1)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvE[index1] + DiffE[index1];
                    				
					if((rank == (np-1)) && (i==(ni-5)))
						temp += AdvEE[index1]*BCRU;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	
	//S
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;	
	for(int i=i1; i<i2; i++)
	{
		for(int j=2; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j-1)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvS[index1] + DiffS[index1];
                    									
					if(j==2)
						temp += AdvSS[index1]*BCBU;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	
	//N
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-2; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j+1)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvN[index1]+DiffN[index1];
                    				
					if(j==(nj-3))
						temp += AdvNN[index1]*BCTU;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	//RR
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=2; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k-1);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvRR[index1] + DiffRR[index1];
                    
					if(k==2)
						temp += AdvRRR[index1]*BCRRU;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	//F
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-2; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k+1);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvF[index1]+DiffF[index1];
                   
                    if(k==(nk-3))
						temp += AdvFF[index1]*BCFU;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	//WW
	if(rank == 0)
		i1 = 5;
	if(rank == (np-1))
		i2 = ni-3;
			
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i-2)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvWW[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	//checked coeff upto WW
	
	//EE
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-5;
		
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+2)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvEE[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	//SSCell
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
	for(int i=i1; i<i2; i++)
	{
		for(int j=3; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j-2)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvSS[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	//NN
	for(int i=i1; i<i2; i++)
	{		
		for(int j=1; j<nj-3; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j+2)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvNN[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	//RRRCell
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=3; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k-2);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvRRR[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	//FF
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-3; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k+2);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvFF[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
				{
					temp = -ucellold[index1] + AdvRhsX[index1] + DiffRhsX[index1];
					VecSetValues(b,1,&ix[index1],&temp,INSERT_VALUES);
				
				}
				
			}
        }
    }
        
    MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY);
	MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY);
	VecAssemblyBegin(b);
	VecAssemblyEnd(b);
	
	//set initial guess
    for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
					VecSetValues(x,1,&ix[index1],&ucell[index1],INSERT_VALUES);
            }
        }
    }
    
    VecAssemblyBegin(x);
	VecAssemblyEnd(x);
	
	KSP ksp;	//linear solver
	PC pc;		//preconditioner
	KSPCreate(PETSC_COMM_WORLD,&ksp);
	KSPSetOperators(ksp,A,A);
	KSPGetPC(ksp,&pc);
	PCSetType(pc,PCJACOBI);
	KSPSetTolerances(ksp,1.e-6,PETSC_DEFAULT,PETSC_DEFAULT,PETSC_DEFAULT);
	KSPSetType(ksp, KSPBCGS); 
	KSPSetInitialGuessNonzero(ksp,PETSC_TRUE);
	KSPSolve(ksp,b,x);
	KSPGetIterationNumber(ksp,&its);
	cout << "Iterations=" << its << endl;
	
	for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
					VecGetValues(x,1,&ix[index1],&ucell[index1]);
					
                else
					ucell[index1]=u_body[index1];
					
            }
        }
    }	
	
	get_time(&after);
    diff(&before,&after,&time_diff);

    time_s = time_diff.tv_sec + (double)(time_diff.tv_nsec)/1.0e9;
    //cout<<"U velocity time = "<<time_s<<endl;
    	
	VecDestroy(&x);	VecDestroy(&b);
	MatDestroy(&A);
	KSPDestroy(&ksp);
}


void NavierStokes::V_VelocityPrediction(Matrix1D &vcell,Matrix1D &zetacell,Matrix1D &v_body,Matrix1D &vcellold,Matrix1I &ix)
{
    
    timespec before, after, time_diff;
    double time_s;
    
    int i1,i2,index1,index2;
    double temp;
    int its;
    
    get_time(&before);
    Mat A;
	MatCreate(PETSC_COMM_WORLD,&A);
	//MatSetSizes(A,PETSC_DECIDE,PETSC_DECIDE,TotalFluidcells,TotalFluidcells);
	MatSetSizes(A,fluidcells,fluidcells,TotalFluidcells,TotalFluidcells);
	MatSetType(A,MATAIJ);
	MatMPIAIJSetPreallocation(A,13,NULL,10,NULL); //first: non-zeros in diagonal, second: non-zeros in off-diagonal
    MatSeqAIJSetPreallocation(A,13,NULL);
    
    Vec b,x;
    VecCreate(PETSC_COMM_WORLD,&b);
    //VecSetSizes(b,PETSC_DECIDE,TotalFluidcells);
    VecSetSizes(b,fluidcells,TotalFluidcells);
    VecSetType(b,VECMPI);
    VecDuplicate(b,&x);
    
    i1 = 2; i2 = ni-2;
    if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
		
    //PCell
    for(int i=i1; i<i2; i++)
    {
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				if(zetacell[index1]>0)
				{
                   temp = AdvP[index1] + DiffP[index1]-1.0;
                   
				   if((rank == 0) && (i==3))
						temp += (AdvW[index1] + DiffW[index1])*BCLV;
					
					if((rank == (np-1)) && (i==(ni-4)))
						temp += (AdvE[index1] + DiffE[index1])*BCRV;
					
					if(j==1)
						temp += (AdvS[index1] + DiffS[index1])*BCBV;
					
					if(j==(nj-2))
						temp += (AdvN[index1] + DiffN[index1])*BCTV;
					
					if(k==1)
						temp += (AdvRR[index1] + DiffRR[index1])*BCRRV;
					
					if(k==(nk-2))
						temp += (AdvF[index1] + DiffF[index1])*BCFV;
					
					MatSetValues(A,1,&ix[index1],1,&ix[index1],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
    
    
    //West
	if(rank == 0)
		i1 = 4; 
	
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i-1)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvW[index1] + DiffW[index1];
                    								
					if((rank  == 0) && (i==4))
						temp += AdvWW[index1]*BCLV;
						
					MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
				
			
	//E
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-4;
			
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+1)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvE[index1] + DiffE[index1];
                    				
					if((rank == (np-1)) && (i==(ni-5)))
						temp += AdvEE[index1]*BCRV;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
	
	//S
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;	
	for(int i=i1; i<i2; i++)
	{
		for(int j=2; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j-1)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvS[index1] + DiffS[index1];
                    									
					if(j==2)
						temp += AdvSS[index1]*BCBV;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
	
	
	//N
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-2; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j+1)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvN[index1]+DiffN[index1];
                    				
					if(j==(nj-3))
						temp += AdvNN[index1]*BCTV;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//RR
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=2; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k-1);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvRR[index1] + DiffRR[index1];
                    
					if(k==2)
						temp += AdvRRR[index1]*BCRRV;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//F
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-2; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k+1);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvF[index1]+DiffF[index1];
                   
                    if(k==(nk-3))
						temp += AdvFF[index1]*BCFV;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
	
	//WW
	if(rank == 0)
		i1 = 5;
	if(rank == (np-1))
		i2 = ni-3;
			
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i-2)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvWW[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
	//checked coeff upto WW
	
	//EE
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-5;
		
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+2)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvEE[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//SSCell
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
	for(int i=i1; i<i2; i++)
	{
		for(int j=3; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j-2)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvSS[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//NN
	for(int i=i1; i<i2; i++)
	{		
		for(int j=1; j<nj-3; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j+2)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvNN[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//RRRCell
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=3; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k-2);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvRRR[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//FF
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-3; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k+2);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvFF[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	
	for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
				{
					temp = -vcellold[index1] + AdvRhsY[index1] + DiffRhsY[index1];
					VecSetValues(b,1,&ix[index1],&temp,INSERT_VALUES);
				}
			}
        }
    }
    
    MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY);
	MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY);
	VecAssemblyBegin(b);
	VecAssemblyEnd(b);
	
	//set initial guess
    for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
					VecSetValues(x,1,&ix[index1],&vcell[index1],INSERT_VALUES);
            }
        }
    }
    
    VecAssemblyBegin(x);
	VecAssemblyEnd(x);
	
	KSP ksp;	//linear solver
	PC pc;		//preconditioner
	KSPCreate(PETSC_COMM_WORLD,&ksp);
	KSPSetOperators(ksp,A,A);
	KSPGetPC(ksp,&pc);
	PCSetType(pc,PCJACOBI);
	KSPSetTolerances(ksp,1.e-6,PETSC_DEFAULT,PETSC_DEFAULT,PETSC_DEFAULT);
	KSPSetType(ksp, KSPBCGS); 
	KSPSetInitialGuessNonzero(ksp,PETSC_TRUE);
	KSPSolve(ksp,b,x);
	KSPGetIterationNumber(ksp,&its);
	cout << "Iterations=" << its << endl;
	
	for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
					VecGetValues(x,1,&ix[index1],&vcell[index1]);
                else
					vcell[index1]=v_body[index1];
            	
			}
        }
    }
	
	get_time(&after);
    diff(&before,&after,&time_diff);

    time_s = time_diff.tv_sec + (double)(time_diff.tv_nsec)/1.0e9;
    //cout<<"V velocity time = "<<time_s<<endl;
   
	VecDestroy(&x);	VecDestroy(&b);
	MatDestroy(&A);
	KSPDestroy(&ksp);
    
}


void NavierStokes::W_VelocityPrediction(Matrix1D &wcell,Matrix1D &zetacell,Matrix1D &w_body,Matrix1D &wcellold,Matrix1I &ix)
{
    timespec before, after, time_diff;
    double time_s;
    
    int i1,i2,index1,index2;
    double temp;
    int its;
    
    get_time(&before);
    Mat A;
	MatCreate(PETSC_COMM_WORLD,&A);
	//MatSetSizes(A,PETSC_DECIDE,PETSC_DECIDE,TotalFluidcells,TotalFluidcells);
	MatSetSizes(A,fluidcells,fluidcells,TotalFluidcells,TotalFluidcells);
	MatSetType(A,MATAIJ);
	MatMPIAIJSetPreallocation(A,13,NULL,10,NULL); //first: non-zeros in diagonal, second: non-zeros in off-diagonal
    MatSeqAIJSetPreallocation(A,13,NULL);
    
    Vec b,x;
    VecCreate(PETSC_COMM_WORLD,&b);
    //VecSetSizes(b,PETSC_DECIDE,TotalFluidcells);
    VecSetSizes(b,fluidcells,TotalFluidcells);
    VecSetType(b,VECMPI);
    VecDuplicate(b,&x);
    
    i1 = 2; i2 = ni-2;
    if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
		
    //PCell
    for(int i=i1; i<i2; i++)
    {
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				if(zetacell[index1]>0)
				{
                   temp = AdvP[index1] + DiffP[index1]-1.0;
                   
				   if((rank == 0) && (i==3))
						temp += (AdvW[index1] + DiffW[index1])*BCLW;
					
					if((rank == (np-1)) && (i==(ni-4)))
						temp += (AdvE[index1] + DiffE[index1])*BCRW;
					
					if(j==1)
						temp += (AdvS[index1] + DiffS[index1])*BCBW;
					
					if(j==(nj-2))
						temp += (AdvN[index1] + DiffN[index1])*BCTW;
					
					if(k==1)
						temp += (AdvRR[index1] + DiffRR[index1])*BCRRW;
					
					if(k==(nk-2))
						temp += (AdvF[index1] + DiffF[index1])*BCFW;
					
					MatSetValues(A,1,&ix[index1],1,&ix[index1],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
    
    
    //West
	if(rank == 0)
		i1 = 4; 
	
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i-1)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvW[index1] + DiffW[index1];
                    								
					if((rank  == 0) && (i==4))
						temp += AdvWW[index1]*BCLW;
						
					MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
				
			
	//E
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-4;
			
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+1)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvE[index1] + DiffE[index1];
                    				
					if((rank == (np-1)) && (i==(ni-5)))
						temp += AdvEE[index1]*BCRW;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
	
	//S
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;	
	for(int i=i1; i<i2; i++)
	{
		for(int j=2; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j-1)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvS[index1] + DiffS[index1];
                    									
					if(j==2)
						temp += AdvSS[index1]*BCBW;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
	
	
	//N
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-2; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j+1)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvN[index1]+DiffN[index1];
                    				
					if(j==(nj-3))
						temp += AdvNN[index1]*BCTW;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//RR
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=2; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k-1);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvRR[index1] + DiffRR[index1];
                    
					if(k==2)
						temp += AdvRRR[index1]*BCRRW;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//F
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-2; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k+1);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvF[index1]+DiffF[index1];
                   
                    if(k==(nk-3))
						temp += AdvFF[index1]*BCFW;
						
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
	
	//WW
	if(rank == 0)
		i1 = 5;
	if(rank == (np-1))
		i2 = ni-3;
			
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i-2)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvWW[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
				
			}
		}
	}
	//checked coeff upto WW
	
	//EE
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-5;
		
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+2)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvEE[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//SSCell
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
	for(int i=i1; i<i2; i++)
	{
		for(int j=3; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j-2)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvSS[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//NN
	for(int i=i1; i<i2; i++)
	{		
		for(int j=1; j<nj-3; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j+2)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvNN[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//RRRCell
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=3; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k-2);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvRRR[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	//FF
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-3; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k+2);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = AdvFF[index1];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				}
			}
		}
	}
	
	
	for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
				{
					temp = -wcellold[index1] + AdvRhsZ[index1] + DiffRhsZ[index1];
					VecSetValues(b,1,&ix[index1],&temp,INSERT_VALUES);
				}
			}
        }
    }
    
    MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY);
	MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY);
	VecAssemblyBegin(b);
	VecAssemblyEnd(b);
	
	//set initial guess
    for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
					VecSetValues(x,1,&ix[index1],&wcell[index1],INSERT_VALUES);
            }
        }
    }
    
    VecAssemblyBegin(x);
	VecAssemblyEnd(x);
	
	KSP ksp;	//linear solver
	PC pc;		//preconditioner
	KSPCreate(PETSC_COMM_WORLD,&ksp);
	KSPSetOperators(ksp,A,A);
	KSPGetPC(ksp,&pc);
	PCSetType(pc,PCJACOBI);
	KSPSetTolerances(ksp,1.e-6,PETSC_DEFAULT,PETSC_DEFAULT,PETSC_DEFAULT);
	KSPSetType(ksp, KSPBCGS);
	KSPSetInitialGuessNonzero(ksp,PETSC_TRUE);
	KSPSolve(ksp,b,x);
	KSPGetIterationNumber(ksp,&its);
	cout << "Iterations=" << its << endl;
	
	for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
					VecGetValues(x,1,&ix[index1],&wcell[index1]);
                else
					wcell[index1]=w_body[index1];
            }
        }
    }
	
	get_time(&after);
    diff(&before,&after,&time_diff);

    time_s = time_diff.tv_sec + (double)(time_diff.tv_nsec)/1.0e9;
    //cout<<"W velocity time = "<<time_s<<endl;
    
	VecDestroy(&x);	VecDestroy(&b);
	MatDestroy(&A);
	KSPDestroy(&ksp);
    
}


void NavierStokes::getMatrixPressure(Mat A,Matrix1D &zetacell,Matrix1I &ix,Matrix1D &dX,Matrix1D &dY,Matrix1D &dZ)
{
	int index1, index2;
	int i1, i2;
	double temp;
	
	i1 = 2; i2 = ni-2;
    if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
		
	//P
    for(int i=i1; i<i2; i++)
    {
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				if(zetacell[index1]>0)
				{
                   temp = DiffP[index1]*Re*dX[i]*dY[j]*dZ[k];
					
					if((rank == 0) && (i==3))
						temp += DiffW[index1]*BCLP*Re*dX[i]*dY[j]*dZ[k];
						
					if((rank == (np-1)) && (i==(ni-4)))	
						temp += DiffE[index1]*BCRP*Re*dX[i]*dY[j]*dZ[k];
					
					if(j==1)
						temp += DiffS[index1]*BCBP*Re*dX[i]*dY[j]*dZ[k];
					
					if(j==(nj-2))
						temp += DiffN[index1]*BCTP*Re*dX[i]*dY[j]*dZ[k];
					
					if(k==1)
						temp += DiffRR[index1]*BCRRP*Re*dX[i]*dY[j]*dZ[k];
					
					if(k==(nk-2))
						temp += DiffF[index1]*BCFP*Re*dX[i]*dY[j]*dZ[k];
					
					index2 = (i+1)*nj*nk + j*nk + k;
					if(zetacell[index2]<=0)		
						temp += DiffE[index1]*Re*dX[i]*dY[j]*dZ[k];
					
					index2 = (i-1)*nj*nk + j*nk + k;
					if(zetacell[index2]<=0)
						temp += DiffW[index1]*Re*dX[i]*dY[j]*dZ[k];
					
					index2 = i*nj*nk + (j+1)*nk + k;
					if(zetacell[index2]<=0)
						temp += DiffN[index1]*Re*dX[i]*dY[j]*dZ[k];
					
					index2 = i*nj*nk + (j-1)*nk + k;
					if(zetacell[index2]<=0)
						temp += DiffS[index1]*Re*dX[i]*dY[j]*dZ[k];
					
					index2 = i*nj*nk + j*nk + (k+1);
					if(zetacell[index2]<=0)
						temp += DiffF[index1]*Re*dX[i]*dY[j]*dZ[k];
					
					index2 = i*nj*nk + j*nk + (k-1);
					if(zetacell[index2]<=0)
						temp += DiffRR[index1]*Re*dX[i]*dY[j]*dZ[k];
					
                   	MatSetValues(A,1,&ix[index1],1,&ix[index1],&temp,INSERT_VALUES);
				
					
				}
				
			}
		}
	}
   
	
    //West
	if(rank == 0)
		i1 = 4; 
	
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i-1)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = DiffW[index1]*Re*dX[i]*dY[j]*dZ[k];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	
	//E
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-4;
			
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+1)*nj*nk + j*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = DiffE[index1]*Re*dX[i]*dY[j]*dZ[k];
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	
	//S
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;	
	for(int i=i1; i<i2; i++)
	{
		for(int j=2; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j-1)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = DiffS[index1]*Re*dX[i]*dY[j]*dZ[k];
					MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	
	//N
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-2; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j+1)*nk + k;
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = DiffN[index1]*Re*dX[i]*dY[j]*dZ[k];	
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
			}
		}
	}
	
	//RR
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=2; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k-1);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = DiffRR[index1]*Re*dX[i]*dY[j]*dZ[k];	
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
			}
		}
	}
	
	//F
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-2; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k+1);
				
				if((zetacell[index1]>0) && (zetacell[index2]>0))
				{
					temp = DiffF[index1]*Re*dX[i]*dY[j]*dZ[k];	
                    MatSetValues(A,1,&ix[index1],1,&ix[index2],&temp,INSERT_VALUES);
				
				}
				
			}
		}
	}
	
	MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY);
	MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY);
	
}


void NavierStokes::PressureSolver(Matrix1D &pcell,Mat A,Matrix1I &ix,Matrix1D &xcell,Matrix1D &ycell,Matrix1D &zcell,
								  Matrix1D &zetacell,Matrix1D &xintface,Matrix1D &yintface,Matrix1D &zintface,Matrix1D &dX,Matrix1D &dY,Matrix1D &dZ)
{
	int i1,i2;
	int index,index1,index2,index3;
	int its;
	double temp;
	
	timespec before, after, time_diff;
    double time_s;

    get_time(&before);
	
    Vec b,x;
    VecCreate(PETSC_COMM_WORLD,&b);
    //VecSetSizes(b,PETSC_DECIDE,TotalFluidcells);
    VecSetSizes(b,fluidcells,TotalFluidcells);
    VecSetType(b,VECMPI);
    VecDuplicate(b,&x);
    
    i1 = 2; i2 = ni-2;
    if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;
    
    for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index  = i*nj*nk + j*nk + k;
				index1 = (i-1)*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j-1)*nk + k;
				index3 = i*nj*nk + j*nk + (k-1);
				
				if(zetacell[index]>0)
				{
					temp = (ueast[index]-ueast[index1])*dY[j]*dZ[k] + (vnorth[index]-vnorth[index2])*dX[i]*dZ[k] + (wfront[index]-wfront[index3])*dX[i]*dY[j];    
					VecSetValues(b,1,&ix[index],&temp,INSERT_VALUES);
				}
			}
        }
    }
    
    VecAssemblyBegin(b);
	VecAssemblyEnd(b);
    
    //set initial guess
    for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index = i*nj*nk + j*nk + k;
				
				if(zetacell[index]>0)
					VecSetValues(x,1,&ix[index],&pcell[index],INSERT_VALUES);
            }
        }
    }
    
    VecAssemblyBegin(x);
	VecAssemblyEnd(x);
	
	KSP ksp;	//linear solver
	PC pc;		//preconditioner
	KSPCreate(PETSC_COMM_WORLD,&ksp);
	KSPSetOperators(ksp,A,A);
	KSPGetPC(ksp,&pc);
	//PCSetType(pc,PCJACOBI);
	//PCSetType(pc,PCILU);
	KSPSetTolerances(ksp,1.e-6,PETSC_DEFAULT,PETSC_DEFAULT,PETSC_DEFAULT);
	//KSPSetType(ksp, KSPBCGS); 
	KSPSetType(ksp, KSPCG); 
	KSPSetInitialGuessNonzero(ksp,PETSC_TRUE);
	KSPSolve(ksp,b,x);
	KSPGetIterationNumber(ksp,&its);
	cout << "Iterations=" << its << endl;
    
    for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index = i*nj*nk + j*nk + k;
				
				if(zetacell[index]>0)
					VecGetValues(x,1,&ix[index],&pcell[index]);
            }
        }
    }
    
    PressureSync(pcell);
         
    for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index  = i*nj*nk + j*nk + k;
				
				index1 = (i-1)*nj*nk + j*nk + k;
				if((zetacell[index1]<=0) && (zetacell[index]>0))
					pcell[index1]=pcell[index];
				if((zetacell[index]<=0) && (zetacell[index1]>0))	//if solid is at interface of processors
					pcell[index] = pcell[index1];	
					
				index1 = (i+1)*nj*nk + j*nk + k;
				if((zetacell[index1]<=0) && (zetacell[index]>0))
					pcell[index1]=pcell[index];
				if((zetacell[index]<=0) && (zetacell[index1]>0))	//if solid is at interface of processors
					pcell[index]=pcell[index1];	
				
				index2 = i*nj*nk + (j-1)*nk + k;
				if((zetacell[index2]<=0) && (zetacell[index]>0))
					pcell[index2]=pcell[index];
					
				index2 = i*nj*nk + (j+1)*nk + k;
				if((zetacell[index2]<=0) && (zetacell[index]>0))
					pcell[index2]=pcell[index];	
				
				index3 = i*nj*nk + j*nk + (k-1);
				if((zetacell[index3]<=0) && (zetacell[index]>0))
					pcell[index3]=pcell[index];
					
				index3 = i*nj*nk + j*nk + (k+1);	
				if((zetacell[index3]<=0) && (zetacell[index]>0))
					pcell[index3]=pcell[index];	
			}
        }
    }
	
	get_time(&after);
    diff(&before,&after,&time_diff);
    time_s = time_diff.tv_sec + (double)(time_diff.tv_nsec)/1.0e9;
    //cout<<"Pressure time = "<<time_s<<endl;
    
    //VecView(b,PETSC_VIEWER_STDOUT_WORLD); 
    
	VecDestroy(&x);	VecDestroy(&b);
	MatDestroy(&A);
	KSPDestroy(&ksp);          
}


void NavierStokes::getFaceVelocity(Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell,Matrix1D &pcell,Matrix1D &u_body,Matrix1D &v_body,Matrix1D &w_body,Matrix1D &xcell,Matrix1D &ycell,Matrix1D &zcell)
{
	int i1,i2;
	int index1,index2;
	
	i1 = 2; i2 = ni-2;
	if(rank == (np-1))
		i2 = ni-3;
	for(int i=i1;i<i2;i++)
    {
		for(int j=0;j<nj;j++)
		{
			for(int k=0;k<nk;k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = (i+1)*nj*nk + j*nk + k;
				
				ueast[index1]	= signcell[index1]*signcell[index2]*(coeff1x[index1]*ucell[index1] + coeff2x[index1]*ucell[index2] + 
								  delt*(pcell[index1]-pcell[index2])/(xcell[i+1]-xcell[i])) + 
								  (1-signcell[index1])*u_body[index1] + signcell[index1]*(1-signcell[index2])*u_body[index2];
			}
		}
	}
   
	i2 = ni-2; 
	for(int i=i1;i<i2;i++)
    {
		for(int j=0;j<nj-1;j++)
		{
			for(int k=0;k<nk;k++)
			{
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + (j+1)*nk + k;
				
				vnorth[index1] = signcell[index1]*signcell[index2]*(coeff1y[index1]*vcell[index1] + coeff2y[index1]*vcell[index2] +
								  delt*(pcell[index1]-pcell[index2])/(ycell[j+1]-ycell[j])) +
								  (1-signcell[index1])*v_body[index1] + signcell[index1]*(1-signcell[index2])*v_body[index2];
			}
		}
	}
	
	for(int i=i1;i<i2;i++)
    {
		for(int j=0;j<nj;j++)
		{
			for(int k=0;k<nk-1;k++)
			{	
				index1 = i*nj*nk + j*nk + k;
				index2 = i*nj*nk + j*nk + (k+1);
								  
				wfront[index1] = signcell[index1]*signcell[index2]*(coeff1z[index1]*wcell[index1] + coeff2z[index1]*wcell[index2] +
								  delt*(pcell[index1]-pcell[index2])/(zcell[k+1]-zcell[k])) +
								  (1-signcell[index1])*w_body[index1] + signcell[index1]*(1-signcell[index2])*w_body[index2];
			}
		}
	}
    
}


void NavierStokes::getVelocity(Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell,Matrix1D &pcell,Matrix1D &dX,Matrix1D &dY,Matrix1D &dZ)
{
	int i1,i2;
	int index1,index2;
	
	Matrix1D peast, pnorth, pfront;
	
	peast.resize(ni*nj*nk,0.0);	
	pnorth.resize(ni*nj*nk,0.0);	
	pfront.resize(ni*nj*nk,0.0);
		
	peast=pcell;
	pnorth=pcell;
	pfront=pcell;
    
    i1 = 2; i2 = ni-2;
    if(rank == 0)
		i1 = 3;
    if(rank == (np-1))
		i2 = ni-3;
    for(int i=i1; i<i2; i++)
    {
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
				
				index2 = (i+1)*nj*nk + j*nk + k;				
				peast[index1]=  signcell[index1]*signcell[index2]*(coeff1x[index1]*pcell[index1] + coeff2x[index1]*pcell[index2]) +
								 (1-signcell[index1])*pcell[index2] + signcell[index1]*(1-signcell[index2])*pcell[index1];
				
				index2 = i*nj*nk + (j+1)*nk + k;
				pnorth[index1]= signcell[index1]*signcell[index2]*(coeff1y[index1]*pcell[index1] + coeff2y[index1]*pcell[index2]) +
								 (1-signcell[index1])*pcell[index2] + signcell[index1]*(1-signcell[index2])*pcell[index1];
				
				index2 = i*nj*nk + j*nk + (k+1);				
				pfront[index1]= signcell[index1]*signcell[index2]*(coeff1z[index1]*pcell[index1] + coeff2z[index1]*pcell[index2]) +
								 (1-signcell[index1])*pcell[index2] + signcell[index1]*(1-signcell[index2])*pcell[index1];
			}
		}
	}	
				
	FacePressureSync(peast);
	
	for(int i=i1; i<i2; i++)
    {
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index1 = i*nj*nk + j*nk + k;
							
				index2 = (i-1)*nj*nk + j*nk + k;				 
				ucell[index1] += signcell[index1]*(peast[index2]-peast[index1])*delt/dX[i];				 
				index2 = i*nj*nk + (j-1)*nk + k;
				vcell[index1] += signcell[index1]*(pnorth[index2]-pnorth[index1])*delt/dY[j];
				index2 = i*nj*nk + j*nk + (k-1);
				wcell[index1] += signcell[index1]*(pfront[index2]-pfront[index1])*delt/dZ[k];
			}
		}
	}
    
}


double NavierStokes::max(double a, double b)
{
	if(a>b)
		return a;
	else if(a<b)
		return b;
	else
		return a;	
}

double NavierStokes::min(double a, double b)
{
	if(a<b)
		return a;
	else if(a>b)
		return b;
	else
		return a;	
}

double NavierStokes::SqNorm(Matrix1D &A,Matrix1D &B)
{
	double rms=0;
	int i1,i2;
	int index;
	
	i1 = 2; i2 = ni-2;
	if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = ni-3;	
	for(int i=i1; i<i2; i++)
	{
		for(int j=1; j<nj-1; j++)
		{
			for(int k=1; k<nk-1; k++)
			{
				index = i*nj*nk + j*nk + k;	
				rms += (A[index]-B[index])*(A[index]-B[index]);
			}
		}
	}
	
	rms /= fluidcells;
	rms = sqrt(rms);
	return rms;
}


void NavierStokes::FaceVelSync()
{
	int msg_tag, index;
	MPI_Status status;
	
	////i-1 value of ueast to be synchronized	
	if(rank != (np-1))
	{
		index = (1+(Iend-Istart))*nj*nk + 0*nk + 0;
		msg_tag = rank;
		MPI_Send(&ueast[index],(1*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
	}
	
	if(rank != 0)
	{
		
		index = 1*nj*nk + 0*nk + 0;
		msg_tag = (rank-1);
		MPI_Recv(&ueast[index],(1*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
	}	
}


void NavierStokes::UVWSync(Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell)
{
	int msg_tag, index;
	MPI_Status status;
	
	//send data of first 2 rows from 1 proc to the last rows of another proc
	if(rank != 0)
	{
		index = 2*nj*nk + 0*nk + 0;	//send actual first row
		msg_tag = rank*10;
		MPI_Send(&ucell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);	//two rows common -> sent to former processor
		msg_tag = rank*11;
		MPI_Send(&vcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*12;
		MPI_Send(&wcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
	}
		
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart))*nj*nk + 0*nk + 0;
		msg_tag = (rank+1)*10;
		MPI_Recv(&ucell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank+1)*11;
		MPI_Recv(&vcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank+1)*12;
		MPI_Recv(&wcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
	}
	
	//send data of last 2 rows of 1 proc to the first 2 rows of another proc
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart)-2)*nj*nk + 0*nk + 0;
		msg_tag = rank*13;
		MPI_Send(&ucell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*14;
		MPI_Send(&vcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*15;
		MPI_Send(&wcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
	}
	
	if(rank != 0)
	{
		index = 0*nj*nk + 0*nk + 0;
		msg_tag = (rank-1)*13;
		MPI_Recv(&ucell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank-1)*14;
		MPI_Recv(&vcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank-1)*15;
		MPI_Recv(&wcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
	}	
	
}


void NavierStokes::PressureSync(Matrix1D &pcell)
{
	int msg_tag, index;
	MPI_Status status;
	
	//send data of first 2 rows from 1 proc to the last rows of another proc
	if(rank != 0)
	{
		index = 2*nj*nk + 0*nk + 0;	//send actual first row
		msg_tag = rank*15;
		MPI_Send(&pcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);	//two rows common -> sent to former processor
	}
		
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart))*nj*nk + 0*nk + 0;
		msg_tag = (rank+1)*15;
		MPI_Recv(&pcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
	}
	
	//send data of last 2 rows of 1 proc to the first 2 rows of another proc
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart)-2)*nj*nk + 0*nk + 0;
		msg_tag = rank*16;
		MPI_Send(&pcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
	}
	
	if(rank != 0)
	{
		index = 0*nj*nk + 0*nk + 0;
		msg_tag = (rank-1)*16;
		MPI_Recv(&pcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
	}	
	
}


void NavierStokes::FacePressureSync(Matrix1D &peast)
{
	int msg_tag, index;
	MPI_Status status;
	
	////i-1 value of peast to be synchronized	
	if(rank != (np-1))
	{
		index = (1+(Iend-Istart))*nj*nk + 0*nk + 0;
		msg_tag = rank;
		MPI_Send(&peast[index],(1*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
	}
	
	if(rank != 0)
	{
		
		index = 1*nj*nk + 0*nk + 0;
		msg_tag = (rank-1);
		MPI_Recv(&peast[index],(1*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
	}	
}
