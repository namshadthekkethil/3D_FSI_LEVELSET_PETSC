#include "LevelSet.h"
#include <ctime>


LevelSet::LevelSet()
{

}

LevelSet::~LevelSet()
{

}

/////////////////////////////////////
void LevelSet::SetLevelSet(int newNi,int newNj,int newNk, int newIstart,int newIend, int newJstart,int newJend,int newKstart, int newKend, double newDx, double newDy, double newDz)
{
    ni=newNi;
    nj=newNj;
    nk=newNk;
    
    istart=newIstart;
    iend=newIend;
    jstart=newJstart;
    jend=newJend;
    kstart=newKstart;
    kend=newKend;
    
    dx=newDx;
    dy=newDy;
    dz=newDz;
}
///////////////////////////////////

void LevelSet::getLevelSet(Matrix1D &xgrid,Matrix1D &ygrid,Matrix1D &zgrid,Matrix1D &zetacell,double displacement,int Istart_p,double a,double b,double c)
{
	//based on http://wwwf.imperial.ac.uk/~rn/distance2ellipse.pdf
	int index, count;
	double x,y,z;
	double xe, ye, ze;
	double f,g;
	double theta, phi, dtheta, dphi;
	double error, epsilon;
	double xcen=7.+displacement, ycen=8., zcen=8.;
	double J11, J12, J21, J22, J;
	double distance;
	
	for(int i=2;i<ni-2;i++)
    {
	   for(int j=0;j<nj;j++)
	   {
		   for(int k=0;k<nk;k++)
		   {
			   index = i*nj*nk + j*nk + k;
			   zetacell[index] = 1.;
		   }
		}
	}
	
	
	for(int i=2;i<ni-2;i++)
	{
	   for(int j=jstart;j<=jend;j++)
	   {
		   for(int k=kstart;k<=kend;k++)
		   {
			   if( ((i+Istart_p-2)>=istart) && ((i+Istart_p-2)<=iend) )
			    {
					index = i*nj*nk + j*nk + k;
					
					x= xgrid[i]-xcen;	y= ygrid[j]-ycen;	z= zgrid[k]-zcen;
					//theta=0.;	phi=0.;
					theta= atan2(a*y,b*x);
					phi=   atan2(z,c*sqrt((x/a)*(x/a) + (y/b)*(y/b)));
					dtheta=0.;	dphi=0.;
					
					error=10.;	epsilon= 0.0001;
					count=0; 
					while(error>epsilon)
					{
						count++;
						theta += dtheta;	phi += dphi;
						
						f= (a*a - b*b)*cos(theta)*sin(theta)*cos(phi) - x*a*sin(theta) + y*b*cos(theta);
						g= (a*a*cos(theta)*cos(theta) + b*b*sin(theta)*sin(theta) - c*c)*sin(phi)*cos(phi) - x*a*sin(phi)*cos(theta)
							- y*b*sin(phi)*sin(theta) + z*c*cos(phi);
					
						J11= (a*a - b*b)*cos(phi)*(cos(theta)*cos(theta) - sin(theta)*sin(theta)) - x*a*cos(theta) - y*b*sin(theta);
						J12= - (a*a - b*b)*cos(theta)*sin(theta)*sin(phi);
						J21= -2.*(a*a - b*b)*cos(theta)*sin(theta)*sin(phi)*cos(phi) + x*a*sin(phi)*sin(theta) - y*b*sin(phi)*cos(theta);
						J22= (a*a*cos(theta)*cos(theta) + b*b*sin(theta)*sin(theta) - c*c)*(cos(phi)*cos(phi) - sin(phi)*sin(phi))
							 - x*a*cos(phi)*cos(theta) - y*b*cos(phi)*sin(theta) - z*c*sin(phi);
						J= J11*J22 - J12*J21;
						if(J==0.)
							cout << "J=0 at (" << xgrid[i] << "," << ygrid[j] << "," << zgrid[k] << ")" << endl;
						
						dtheta = -(J22*f - J12*g)/J;
						dphi   = -(-J21*f + J11*g)/J;
						
						error = max(fabs(dtheta),fabs(dphi));
						
						if(count > 10000)
						{
							//cout << "excess iterations at (" << xgrid[i] << "," << ygrid[j] << "," << zgrid[k] << ")" << endl;
							//all such points are inside ellipsoid
							break;
						}
					}
					
					//if(count > 50)
						//cout << "iter= " << count << " at (" << xgrid[i] << "," << ygrid[j] << "," << zgrid[k] << ")" << endl;
										
					xe= a*cos(phi)*cos(theta);	ye= b*cos(phi)*sin(theta);	ze= c*sin(phi);
					distance = (xe-x)*(xe-x) + (ye-y)*(ye-y) + (ze-z)*(ze-z);
					
					if( ((x/a)*(x/a) + (y/b)*(y/b) + (z/c)*(z/c)) <= 1.)
						zetacell[index]= -1.*sqrt(distance);
					else
						zetacell[index]= sqrt(distance);						
				}
			}
		}
	}
}


void LevelSet::getBodyVelocity(Matrix1D &u_body,Matrix1D &v_body,Matrix1D &w_body,Matrix1D &zetacell,double velocity_sphere)
{
	int index;
    for(int i=0; i<ni; i++)
    {
		for(int j=0; j<nj; j++)
		{
			for(int k=0; k<nk; k++)
			{
				index = i*nj*nk + j*nk + k;
				
				u_body[index] = 0.;
				v_body[index] = 0.;
				w_body[index] = 0.;
				
				if(zetacell[index] <= 0.)
					v_body[index] = velocity_sphere;
			}
		}
	}
}


void LevelSet::getInterface(Matrix1D &zetacell,Matrix1D &xintface,Matrix1D &yintface,Matrix1D &zintface,Matrix1D &xgrid,Matrix1D &ygrid,Matrix1D &zgrid,Matrix1D &dX,Matrix1D &dY,Matrix1D &dZ,int rank,int np)
{
	int index1, index2; 
	
	int iend;
	iend = ni-2;
	
	if(rank == (np-1))
		iend = ni-3;
	
	//for(int i=0; i<ni-1; i++)
	for(int i=2; i<iend; i++)
    {
        for(int j=0; j<nj-1; j++)
        {
            for(int k=0; k<nk-1; k++)
            {
				index1 = i*nj*nk + j*nk + k;
				
				index2 = (i+1)*nj*nk + j*nk + k;
				xintface[index1] = xgrid[i]+(dX[i]/2.0);
				if( (zetacell[index1] * zetacell[index2]) <= 0 )
				{
					xintface[index1] = xgrid[i] + ( (xgrid[i+1] - xgrid[i]) * fabs(zetacell[index1]) /fabs(zetacell[index2]-zetacell[index1]) );

					if(fabs(xgrid[i]-xintface[index1])<(dx/100))
						xintface[index1] = xgrid[i]+ (dx/100);
					if(fabs(xgrid[i+1]-xintface[index1])< (dx/100))
						xintface[index1]=xgrid[i+1]- (dx/100);

					if(zetacell[index1]==0)
						xintface[index1]=xgrid[i];
				}
				
				
				index2 = i*nj*nk + (j+1)*nk + k;				
				yintface[index1] = ygrid[j]+(dY[j]/2.0);
				if( (zetacell[index1] * zetacell[index2]) <= 0 )
				{
					yintface[index1] = ygrid[j] + ( (ygrid[j+1] - ygrid[j]) * fabs(zetacell[index1]) /fabs(zetacell[index2]-zetacell[index1]) );

					if(fabs(ygrid[j]-yintface[index1])< (dy/100))
						yintface[index1] = ygrid[j]+ (dy/100);
					if(fabs(ygrid[j+1]-yintface[index1])< (dy/100))
						yintface[index1] = ygrid[j+1]- (dy/100);

					if(zetacell[index1]==0)
						yintface[index1]=ygrid[j];
				}
				
				
				index2 = i*nj*nk + j*nk + (k+1);
				zintface[index1] = zgrid[k]+(dZ[k]/2.0);
                if((zetacell[index1] * zetacell[index2]) <=0 )
                {
                    zintface[index1] = zgrid[k] + ( (zgrid[k+1] - zgrid[k]) * fabs(zetacell[index1]) /fabs(zetacell[index2]-zetacell[index1])  );
                    
                    if(fabs(zgrid[k]-zintface[index1]) < (dz/100))
                        zintface[index1] = zgrid[k]+ (dz/100);
                    if(fabs(zgrid[k+1]-zintface[index1])< (dz/100))
                        zintface[index1] = zgrid[k+1]-(dz/100);

                    if(zetacell[index1]==0)
                        zintface[index1]=zgrid[k];
                }
                
			}
        }
    }
	
	if(rank == (np-1))
	{
		for(int j=0; j<nj; j++)
		{
			for(int k=0; k<nk; k++)
			{
				//index1 = (ni-1)*nj*nk + j*nk + k;
				//index2 = (ni-2)*nj*nk + j*nk + k;
				index1 = (ni-3)*nj*nk + j*nk + k;
				index2 = (ni-4)*nj*nk + j*nk + k;
				zintface[index1] = zintface[index2];
				yintface[index1] = yintface[index2];
				//xintface[index1] = xgrid[ni-1];
				xintface[index1] = xgrid[ni-3];
			}
		}
	}
	
	

    //for(int i=0; i<ni; i++)
    for(int i=2; i<ni-2; i++)
    {
		for(int k=0; k<nk; k++)
		{
			index1 = i*nj*nk + (nj-1)*nk + k;
			index2 = i*nj*nk + (nj-2)*nk + k;
			xintface[index1] = xintface[index2];
			zintface[index1] = zintface[index2];
			yintface[index1] = ygrid[nj-1];
		}
	}
	
	
	//for(int i=0; i<ni; i++)
	for(int i=2; i<ni-2; i++)
	{
		for(int j=0; j<nj; j++)
		{
			index1 = i*nj*nk + j*nk + (nk-1);
			index2 = i*nj*nk + j*nk + (nk-2);
			xintface[index1] = xintface[index2];
			yintface[index1] = yintface[index2];
			zintface[index1] = zgrid[nk-1];
		}
	}
	
}

int LevelSet::getFluidcells(int ni,int nj,int nk,Matrix1D &zetacell,int rank,int np)
{
    int count_ij=0, index;
    int i1, i2;
    
    i1 = 2;	
    i2 = (ni-2);
    
    if(rank == 0)
		i1 = 3;
	if(rank == (np-1))
		i2 = (ni-3);	
    
    //for(int i=1; i<ni-1; i++)
    for(int i=i1; i<i2; i++)
    {
        for(int j=1; j<nj-1; j++)
        {
			for(int k=1; k<nk-1; k++)
			{
				index = i*nj*nk + j*nk + k;
				if(zetacell[index]>0)
					count_ij++;
			}
		}
	}
	
    return count_ij;
}


int LevelSet::check_intersection(Matrix1D pt, Matrix1D u, Matrix1D v, Matrix1D w, double x, double y_fluid, double z)
{
	//Based on Moller-Trumbore Intersection Algo////
	const float epsilon = 0.0000001;
	Matrix1D RandomPoint(3,0.), RayVector(3,0.), h(3,0.), q(3,0.);
	double a,f,u1,v1,t;
	
	RandomPoint[0]=x;	RandomPoint[1]=y_fluid;	RandomPoint[2]=z; //pt in fluid
	RayVector[0] = RandomPoint[0]-pt[0];	RayVector[1] = RandomPoint[1]-pt[1];	RayVector[2] = RandomPoint[2]-pt[2];
	
	h[0] = (RayVector[1]*v[2])-(RayVector[2]*v[1]);	h[1] = (RayVector[2]*v[0])-(RayVector[0]*v[2]);	h[2] = (RayVector[0]*v[1])-(RayVector[1]*v[0]);
	a = u[0]*h[0] + u[1]*h[1] + u[2]*h[2];
	
	if( (a > -epsilon) && (a < epsilon) )
		return 0;
		
	f = 1.0/a;
	u1 = f * (w[0]*h[0] + w[1]*h[1] + w[2]*h[2]);
	
	if( (u1 < 0.0) || (u1 > 1.0) )
		return 0;
	
	q[0] = (w[1]*u[2])-(w[2]*u[1]);	q[1] = (w[2]*u[0])-(w[0]*u[2]);	q[2] = (w[0]*u[1])-(w[1]*u[0]);	
	v1 = f * (RayVector[0]*q[0] + RayVector[1]*q[1] + RayVector[2]*q[2]);	
	if( (v1 < 0.0) || ( (u1+v1) > 1.0) )
		return 0;
		
	t = f * (v[0]*q[0] + v[1]*q[1] + v[2]*q[2]);
	if(t > epsilon)
		return 1;
	else
		return 0;
}	
