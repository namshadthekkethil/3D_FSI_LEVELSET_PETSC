/*To be done
* incorporate sharevar in frame writing
* check writing file in binary format
* incorpoarate body velocity calculation
*/

#include "UnsteadyLoop.h"


UnsteadyLoop::UnsteadyLoop()
{

}

UnsteadyLoop::~UnsteadyLoop()
{

}


void UnsteadyLoop::calcLoop()
{
	MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
	MPI_Comm_size(MPI_COMM_WORLD, &np);
			
	Input input;
	Frame frame;
	LevelSet levelset;
	
	timespec before, after, time_diff;
	double time_s;
	int size_p;
	
	input.getInput(hault,Re,body);
	input.getGridSize(ni,nj,nk,i_start_weno,i_end_weno,j_start_weno,j_end_weno,k_start_weno,k_end_weno,dx_finest,dy_finest,dz_finest);
	input.getGrid(ni,nj,nk,xGrid,yGrid,zGrid,dX,dY,dZ);
	input.getTimeStep(delt,iterations_per_cycle);
	input.getBoundaryType(BCLU,BCRU,BCBU,BCTU,BCRRU,BCFU,BCLV,BCRV,BCBV,BCTV,BCRRV,BCFV,BCLW,BCRW,BCBW,BCTW,BCRRW,BCFW,BCLP,BCRP,BCBP,BCTP,BCRRP,BCFP);
	input.getEllipsoidParam(a_E,b_E,c_E);
	
	input.getResidual(resid_vel_pred,resid_pressure,resid_mass_loop);
	input.getVIV(viv);
	if(viv)
		input.getVIVparameters(mass,zeta,f);
	//input taken by all processors: negligible time involved
	
	displacement_y = displacement_old_y=0.;
	velocity_y = velocity_old_y=0.;
	viv_residual_y = 0.;
		
	if(hault == 1)
	{
		if(viv)
		{
			ifstream f1;
			f1.open("VIV_RESTART.dat");
			f1 >> displacement_y;
			f1 >> velocity_y;
			f1.close();
		}
	}
	
	Mat temp;	//temporary matrix to decide matrix partition for different processors
	MatCreate(PETSC_COMM_WORLD,&temp);
	MatSetSizes(temp,PETSC_DECIDE,PETSC_DECIDE,ni,nj);
	MatSetType(temp,MATMPIDENSE);
	MatMPIDenseSetPreallocation(temp,NULL);
	MatGetOwnershipRange(temp,&Istart,&Iend);
	MatDestroy(&temp);
	
	size_p = Iend-Istart + 4;		//2 left, 2 right
	
	xGrid_p.resize(size_p*nj*nk,0.0);	dX_p.resize(size_p*nj*nk,0.0);
	for(int i=0; i<ni; i++)
	{
		if( ((i-Istart+2) >= 0) && ((Iend-i+2) >= 0))
		{
			xGrid_p[i-Istart+2] = xGrid[i];
			dX_p[i-Istart+2]    = dX[i];
		}
	}
	// xGrid_p: grid for each processor 
		
	Initialisation initial_value(size_p,nj,nk,BCLU,BCRU,BCBU,BCTU,BCRRU,BCFU,BCLV,BCRV,BCBV,BCTV,BCRRV,BCFV,BCLW,BCRW,BCBW,BCTW,BCRRW,BCFW,BCLP,BCRP,BCBP,BCTP,BCRRP,BCFP);
	initial_value.getInitial(hault,ucell,vcell,wcell,pcell,zetacell,ucellold,vcellold,wcellold,zetacellold,u_body,v_body,w_body,restart_time);
	if(hault == 1)
	{
		scatterData();
	}
	initial_value.getBoundaryValuesVelocity(ucell,vcell,wcell,rank,np);
	initial_value.getBoundaryValuesPressure(pcell,rank,np);
	UVWZetaSync();
	
	xintface.resize(size_p*nj*nk,0.0);
	yintface.resize(size_p*nj*nk,0.0);
	zintface.resize(size_p*nj*nk,0.0);
	
	levelset.SetLevelSet(size_p,nj,nk,i_start_weno,i_end_weno,j_start_weno,j_end_weno,k_start_weno,k_end_weno,dx_finest,dy_finest,dz_finest);	
	if(body)
	{
		timespec before1, after1, time_diff1;
		double time_s1;
		get_time(&before1);
		levelset.getLevelSet(xGrid_p,yGrid,zGrid,zetacell,displacement_y,Istart,a_E,b_E,c_E);
		get_time(&after1);
		diff(&before1,&after1,&time_diff1);
		time_s1 = time_diff1.tv_sec + (double)(time_diff1.tv_nsec)/1.0e9;
		cout << "Levelset time = " << time_s1 << endl;
		levelset.getBodyVelocity(u_body,v_body,w_body,zetacell,velocity_y);
	}
	ZetaSync();
	
	time_count = 0;
	ttime = 0.;
	
	if(rank == 0)
	{
		if(hault==1)
		{
			ifstream f1;
			f1.open("TIME_RESTART.dat");
			f1 >> ttime;
			f1 >> time_count;
			f1.close();
		}
	}
	MPI_Bcast(&time_count,1,MPI_INT,0,MPI_COMM_WORLD);
	MPI_Bcast(&ttime,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
	
	frame.getFrame(fstart,fend,finterv);
	
	gatherData();
	
	if(rank == 0)
	{
		timespec before1, after1, time_diff1;
		double time_s1;
		get_time(&before1);
		frame.plotFrame(xGrid,yGrid,zGrid,u_complete,v_complete,w_complete,P_complete,zeta_complete,time_count,ni,nj,nk);
		get_time(&after1);
		diff(&before1,&after1,&time_diff1);
		time_s1 = time_diff1.tv_sec + (double)(time_diff1.tv_nsec)/1.0e9;
		cout << "Plotting time = " << time_s1 << endl;
	}
	
	PostProcess postProcess(i_start_weno,i_end_weno,j_start_weno,j_end_weno,k_start_weno,k_end_weno,Re,size_p,nj,nk);

	do
    {
		acc=1;
			
		if(rank == 0)
		{				
			time_count++;
			ttime += delt;
			cout<<ttime<<endl;
		}
		
		MPI_Bcast(&time_count,1,MPI_INT,0,MPI_COMM_WORLD);
		MPI_Bcast(&ttime,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
		
				
		ucellold=ucell;
		vcellold=vcell;
		wcellold=wcell;
		zetacellold=zetacell;
		displacement_old_y = displacement_y;
		velocity_old_y = velocity_y;
		viv_residual_y = 0.;
						
		if(body)
		{
			levelset.getLevelSet(xGrid_p,yGrid,zGrid,zetacell,displacement_y,Istart,a_E,b_E,c_E);
			levelset.getBodyVelocity(u_body,v_body,w_body,zetacell,velocity_y);
		}
		ZetaSync(); 
		
		levelset.getInterface(zetacell,xintface,yintface,zintface,xGrid_p,yGrid,zGrid,dX_p,dY,dZ,rank,np);
		IntfaceSync();
		fluidcells = levelset.getFluidcells(size_p,nj,nk,zetacell,rank,np);
		
		NavierStokes fluidsolver(fluidcells,size_p,nj,nk,BCLU,BCRU,BCBU,BCTU,BCRRU,BCFU,BCLV,BCRV,BCBV,BCTV,BCRRV,BCFV,BCLW,BCRW,BCBW,BCTW,BCRRW,BCFW,BCLP,BCRP,BCBP,BCTP,BCRRP,BCFP,delt,dx_finest,dy_finest,dz_finest,Re,resid_vel_pred,resid_pressure,resid_mass_loop,ni);
		
		get_time(&before);		
		fluidsolver.getMassLoop(xGrid_p,yGrid,zGrid,dX_p,dY,dZ,xintface,yintface,zintface,ucell,vcell,wcell,pcell,zetacell,u_body,v_body,w_body,ucellold,vcellold,wcellold,ttime,Istart,Iend);
		get_time(&after);
		diff(&before,&after,&time_diff);
		time_s = time_diff.tv_sec + (double)(time_diff.tv_nsec)/1.0e9;
		cout<<"Navier Stokes time = "<<time_s<<endl;
				
		postProcess.getDragWS(xGrid_p,yGrid,zGrid,dX_p,dY,dZ,ucell,vcell,wcell,pcell,zetacell,ucellold,delt,rank,Istart);
		if(rank == 0)
			postProcess.plotDrag(ttime,0.,np,a_E,b_E,c_E);
			
		postProcess.getLiftWS(xGrid_p,yGrid,zGrid,dX_p,dY,dZ,ucell,vcell,wcell,pcell,zetacell,vcellold,delt,rank,Istart);
		if(rank == 0)
			postProcess.plotLift(ttime,0.,np,a_E,b_E,c_E);
			
		postProcess.getLateralWS(xGrid_p,yGrid,zGrid,dX_p,dY,dZ,ucell,vcell,wcell,pcell,zetacell,wcellold,delt,rank,Istart);	
		if(rank == 0)
			postProcess.plotLateral(ttime,0.,np,a_E,b_E,c_E);
							
		if(((fstart-time_count)%finterv==0)  && (time_count>=fstart) && (time_count<=fend) )
			gatherData();
		
		if(rank == 0)
			frame.plotFrame(xGrid,yGrid,zGrid,u_complete,v_complete,w_complete,P_complete,zeta_complete,time_count,ni,nj,nk);
		
		if(viv	&& (rank==0) && (ttime>2.0))
        {
			double coeff1, coeff2;
		
			coeff1 = 1./(delt*delt) + 4*M_PI*f*zeta/delt;
			coeff2 = coeff1 + 4*M_PI*M_PI*f*f;
	
			displacement_y = displacement_old_y*coeff1 + velocity_old_y/delt + 2.*(postProcess.clwstotal)/(M_PI*mass);
			displacement_y /= coeff2;
			velocity_y = (displacement_y - displacement_old_y)/delt;
			
			ofstream f1;
			f1.open("result/disp.dat",ios::app);
			f1 << ttime << "\t" << displacement_y << "\t" << velocity_y << endl;
			f1.close();
			
			viv_residual_y = displacement_y - displacement_old_y;
			cout << "VIV_residual=" << viv_residual_y << endl;
		} 
		
		MPI_Bcast(&displacement_y,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
		MPI_Bcast(&velocity_y,1,MPI_DOUBLE,0,MPI_COMM_WORLD);   
		
	}
	while(acc!=0);
	
}


void UnsteadyLoop::gatherData()
{
	int msg_tag;
	MPI_Status status;
	int index1, index2;
	
	if(rank != 0)
	{
		msg_tag = rank*100;
		MPI_Send(&Istart,1,MPI_INT,0,msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*100 + 1;
		MPI_Send(&Iend,1,MPI_INT,0,msg_tag,MPI_COMM_WORLD);
				
		msg_tag = rank*100 + 2;
		index1 = 2*nj*nk + 0*nk + 0;
		MPI_Send(&ucell[index1],((Iend-Istart)*nj*nk),MPI_DOUBLE,0,msg_tag,MPI_COMM_WORLD);
		
		msg_tag = rank*100 + 3;
		index1 = 2*nj*nk + 0*nk + 0;
		MPI_Send(&vcell[index1],((Iend-Istart)*nj*nk),MPI_DOUBLE,0,msg_tag,MPI_COMM_WORLD);
	
		msg_tag = rank*100 + 4;
		index1 = 2*nj*nk + 0*nk + 0;
		MPI_Send(&wcell[index1],((Iend-Istart)*nj*nk),MPI_DOUBLE,0,msg_tag,MPI_COMM_WORLD);
	
		msg_tag = rank*100 + 5;
		index1 = 2*nj*nk + 0*nk + 0;
		MPI_Send(&zetacell[index1],((Iend-Istart)*nj*nk),MPI_DOUBLE,0,msg_tag,MPI_COMM_WORLD);
	
		msg_tag = rank*100 + 6;
		index1 = 2*nj*nk + 0*nk + 0;
		MPI_Send(&pcell[index1],((Iend-Istart)*nj*nk),MPI_DOUBLE,0,msg_tag,MPI_COMM_WORLD);
	}
	
	if(rank == 0)
	{
		u_complete.resize(ni*nj*nk,0.0);
		v_complete.resize(ni*nj*nk,0.0);
		w_complete.resize(ni*nj*nk,0.0);
		P_complete.resize(ni*nj*nk,0.0);
		zeta_complete.resize(ni*nj*nk,0.0);
		
		for(int i=Istart; i<Iend; i++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int k=0; k<nk; k++)
				{
					index1 = i*nj*nk + j*nk + k;
					index2 = (i-Istart+2)*nj*nk + j*nk + k;
					u_complete[index1] = ucell[index2];
					v_complete[index1] = vcell[index2];
					w_complete[index1] = wcell[index2];
					P_complete[index1] = pcell[index2];
					zeta_complete[index1] = zetacell[index2];
				}
			}
		}
		
		int start, end;
		for(int n=1; n<np; n++)
		{
			msg_tag = n*100;
			MPI_Recv(&start,1,MPI_INT,n,msg_tag,MPI_COMM_WORLD,&status);
			
			msg_tag = n*100 + 1;
			MPI_Recv(&end,1,MPI_INT,n,msg_tag,MPI_COMM_WORLD,&status);
			
			index1 = start*nj*nk + 0*nk + 0;
			msg_tag = n*100 + 2;		
			MPI_Recv(&u_complete[index1],((end-start)*nj*nk),MPI_DOUBLE,n,msg_tag,MPI_COMM_WORLD,&status);
		
			msg_tag = n*100 + 3;		
			MPI_Recv(&v_complete[index1],((end-start)*nj*nk),MPI_DOUBLE,n,msg_tag,MPI_COMM_WORLD,&status);
		
			msg_tag = n*100 + 4;		
			MPI_Recv(&w_complete[index1],((end-start)*nj*nk),MPI_DOUBLE,n,msg_tag,MPI_COMM_WORLD,&status);
		
			msg_tag = n*100 + 5;		
			MPI_Recv(&zeta_complete[index1],((end-start)*nj*nk),MPI_DOUBLE,n,msg_tag,MPI_COMM_WORLD,&status);
		
			msg_tag = n*100 + 6;		
			MPI_Recv(&P_complete[index1],((end-start)*nj*nk),MPI_DOUBLE,n,msg_tag,MPI_COMM_WORLD,&status);
		}
		
	}
}


void UnsteadyLoop::UVWZetaSync()
{
	int msg_tag, index;
	MPI_Status status;
	
	//send data of first 2 rows from 1 proc to the last rows of another proc
	if(rank != 0)
	{
		index = 2*nj*nk + 0*nk + 0;	//send actual first row
		msg_tag = rank*100;
		MPI_Send(&ucell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);	//two rows common -> sent to former processor
		msg_tag = rank*131;
		MPI_Send(&vcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*141;
		MPI_Send(&wcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*151;
		MPI_Send(&zetacell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
	}
		
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart))*nj*nk + 0*nk + 0;
		msg_tag = (rank+1)*100;
		MPI_Recv(&ucell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank+1)*131;
		MPI_Recv(&vcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank+1)*141;
		MPI_Recv(&wcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank+1)*151;
		MPI_Recv(&zetacell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
	}
	
	//send data of last 2 rows of 1 proc to the first 2 rows of another proc
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart)-2)*nj*nk + 0*nk + 0;
		msg_tag = rank*200;
		MPI_Send(&ucell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*231;
		MPI_Send(&vcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*241;
		MPI_Send(&wcell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*251;
		MPI_Send(&zetacell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
	}
	
	if(rank != 0)
	{
		index = 0*nj*nk + 0*nk + 0;
		msg_tag = (rank-1)*200;
		MPI_Recv(&ucell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank-1)*231;
		MPI_Recv(&vcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank-1)*241;
		MPI_Recv(&wcell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank-1)*251;
		MPI_Recv(&zetacell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
	}	
	
}


void UnsteadyLoop::ZetaSync()
{
	int msg_tag, index;
	MPI_Status status;
	
	//send data of first 2 rows from 1 proc to the last rows of another proc
	if(rank != 0)
	{
		index = 2*nj*nk + 0*nk + 0;	//send actual first row
		msg_tag = 1;
		MPI_Send(&zetacell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
		msg_tag = 2;
		MPI_Send(&u_body[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
		msg_tag = 3;
		MPI_Send(&v_body[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
		msg_tag = 4;
		MPI_Send(&w_body[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
	}
		
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart))*nj*nk + 0*nk + 0;
		msg_tag = 1;
		MPI_Recv(&zetacell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = 2;
		MPI_Recv(&u_body[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = 3;
		MPI_Recv(&v_body[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = 4;
		MPI_Recv(&w_body[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
	}
	
	//send data of last 2 rows of 1 proc to the first 2 rows of another proc
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart)-2)*nj*nk + 0*nk + 0;
		msg_tag = 5;
		MPI_Send(&zetacell[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = 6;
		MPI_Send(&u_body[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = 7;
		MPI_Send(&v_body[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = 8;
		MPI_Send(&w_body[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
	}
	
	if(rank != 0)
	{
		index = 0*nj*nk + 0*nk + 0;
		msg_tag = 5;
		MPI_Recv(&zetacell[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = 6;
		MPI_Recv(&u_body[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = 7;
		MPI_Recv(&v_body[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = 8;
		MPI_Recv(&w_body[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
	}	
	
}


void UnsteadyLoop::IntfaceSync()
{
	int msg_tag, index;
	MPI_Status status;
	
	//send data of first 2 rows from 1 proc to the last rows of another proc
	//random message tags
	if(rank != 0)
	{
		index = 2*nj*nk + 0*nk + 0;	//send actual first row
		msg_tag = rank*171;
		MPI_Send(&xintface[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*181;
		MPI_Send(&yintface[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*191;
		MPI_Send(&zintface[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD);
	}
		
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart))*nj*nk + 0*nk + 0;
		msg_tag = (rank+1)*171;
		MPI_Recv(&xintface[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank+1)*181;
		MPI_Recv(&yintface[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank+1)*191;
		MPI_Recv(&zintface[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD,&status);
	}
	
	//send data of last 2 rows of 1 proc to the first 2 rows of another proc
	if(rank != (np-1))
	{
		index = (2+(Iend-Istart)-2)*nj*nk + 0*nk + 0;
		msg_tag = rank*271;
		MPI_Send(&xintface[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*281;
		MPI_Send(&yintface[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*291;
		MPI_Send(&zintface[index],(2*nj*nk),MPI_DOUBLE,(rank+1),msg_tag,MPI_COMM_WORLD);
	}
	
	if(rank != 0)
	{
		index = 0*nj*nk + 0*nk + 0;
		msg_tag = (rank-1)*271;
		MPI_Recv(&xintface[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank-1)*281;
		MPI_Recv(&yintface[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
		msg_tag = (rank-1)*291;
		MPI_Recv(&zintface[index],(2*nj*nk),MPI_DOUBLE,(rank-1),msg_tag,MPI_COMM_WORLD,&status);
	}	
	
}


void UnsteadyLoop::scatterData()
{
	int msg_tag;
	MPI_Status status;
	int index1, index2;
	
	if(rank == 0)
	{
		u_complete.resize(ni*nj*nk,0.0);
		v_complete.resize(ni*nj*nk,0.0);
		w_complete.resize(ni*nj*nk,0.0);
		P_complete.resize(ni*nj*nk,0.0);
		
		ifstream f1;
		f1.open("RESTART_DATA.dat");
		for(int i=0; i<ni; i++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int k=0; k<nk; k++)
				{
					index1 = i*nj*nk + j*nk + k;
					f1 >> u_complete[index1];
				}
			}
		}
		
		for(int i=0; i<ni; i++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int k=0; k<nk; k++)
				{
					index1 = i*nj*nk + j*nk + k;
					f1 >> v_complete[index1];
				}
			}
		}
		
		for(int i=0; i<ni; i++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int k=0; k<nk; k++)
				{
					index1 = i*nj*nk + j*nk + k;
					f1 >> w_complete[index1];
				}
			}
		}
		
		for(int i=0; i<ni; i++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int k=0; k<nk; k++)
				{
					index1 = i*nj*nk + j*nk + k;
					f1 >> P_complete[index1];
				}
			}
		}
		
		f1.close();
		
		for(int i=Istart; i<Iend; i++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int k=0; k<nk; k++)
				{
					index1 = i*nj*nk + j*nk + k;
					index2 = (i-Istart+2)*nj*nk + j*nk + k;
					ucell[index2] = u_complete[index1];
					vcell[index2] = v_complete[index1];
					wcell[index2] = w_complete[index1];
					pcell[index2] = P_complete[index1];
				}
			}
		}
		
		int start, end;
		for(int n=1; n<np; n++)
		{
			msg_tag = n*100;
			MPI_Recv(&start,1,MPI_INT,n,msg_tag,MPI_COMM_WORLD,&status);
			
			msg_tag = n*100 + 1;
			MPI_Recv(&end,1,MPI_INT,n,msg_tag,MPI_COMM_WORLD,&status);
			
			index1 = start*nj*nk + 0*nk + 0;
			msg_tag = n*100 + 2;		
			MPI_Send(&u_complete[index1],((end-start)*nj*nk),MPI_DOUBLE,n,msg_tag,MPI_COMM_WORLD);
		
			msg_tag = n*100 + 3;		
			MPI_Send(&v_complete[index1],((end-start)*nj*nk),MPI_DOUBLE,n,msg_tag,MPI_COMM_WORLD);
		
			msg_tag = n*100 + 4;		
			MPI_Send(&w_complete[index1],((end-start)*nj*nk),MPI_DOUBLE,n,msg_tag,MPI_COMM_WORLD);
		
			msg_tag = n*100 + 5;		
			MPI_Send(&P_complete[index1],((end-start)*nj*nk),MPI_DOUBLE,n,msg_tag,MPI_COMM_WORLD);
		}
		
	}
	
	
	if(rank != 0)
	{
		msg_tag = rank*100;
		MPI_Send(&Istart,1,MPI_INT,0,msg_tag,MPI_COMM_WORLD);
		msg_tag = rank*100 + 1;
		MPI_Send(&Iend,1,MPI_INT,0,msg_tag,MPI_COMM_WORLD);
				
		msg_tag = rank*100 + 2;
		index1 = 2*nj*nk + 0*nk + 0;
		MPI_Recv(&ucell[index1],((Iend-Istart)*nj*nk),MPI_DOUBLE,0,msg_tag,MPI_COMM_WORLD,&status);
		
		msg_tag = rank*100 + 3;
		index1 = 2*nj*nk + 0*nk + 0;
		MPI_Recv(&vcell[index1],((Iend-Istart)*nj*nk),MPI_DOUBLE,0,msg_tag,MPI_COMM_WORLD,&status);
	
		msg_tag = rank*100 + 4;
		index1 = 2*nj*nk + 0*nk + 0;
		MPI_Recv(&wcell[index1],((Iend-Istart)*nj*nk),MPI_DOUBLE,0,msg_tag,MPI_COMM_WORLD,&status);
	
		msg_tag = rank*100 + 5;
		index1 = 2*nj*nk + 0*nk + 0;
		MPI_Recv(&pcell[index1],((Iend-Istart)*nj*nk),MPI_DOUBLE,0,msg_tag,MPI_COMM_WORLD,&status);
	
	}
}
