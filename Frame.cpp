#include "Frame.h"

Frame::Frame()
{

}


Frame::~Frame()
{

}

void Frame::getFrame(int& newfstart,int& newfend,int& newfinterv)
{
    ifstream input_file;
    input_file.open("Input_files/framewrite.dat");

    if(input_file.fail())
    {
        cerr<<"Error opening framewrite.dat"<<endl;
    }

    input_file>>newfstart>>newfend>>newfinterv;
    input_file.close();
    
    fstart=newfstart;
    fend=newfend;
    finterv=newfinterv;
}

void Frame::plotFrame(Matrix1D &xgrid,Matrix1D &ygrid,Matrix1D &zgrid,Matrix1D &ucell,Matrix1D &vcell,Matrix1D &wcell,
					  Matrix1D &pcell,Matrix1D &zetacell,int counter,int ni,int nj,int nk)
{
	//check with sharevar and with binary format
	int index;
	ofstream file1;
    
    if(((fstart-counter)%finterv==0)  && (counter>=fstart) && (counter<=fend) )
    {
        string name="FRAME/F_";
        string fileend=".dat";
        string result;
        char numstr[21];
        sprintf(numstr, "%d", counter);
        result = name + numstr+fileend;
        file1.open(result.c_str());
		
		file1 << "TITLE= UVP\nVARIABLES=X,Y,Z,U,V,W,P,levs\nZONE I=" << ni << ", J=" << nj << ", K=" << nk << ", F=BLOCK" << endl; 
		// add qctiterion
		
		for(int k=0; k<nk; k++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int i=0; i<ni; i++)
				{
					file1 << xgrid[i] << "\t";
				}
				file1 << endl;
			}
			file1 << endl;
		}
		file1 << endl;
		
		
		for(int k=0; k<nk; k++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int i=0; i<ni; i++)
				{
					file1 << ygrid[j] << "\t";
				}
				file1 << endl;
			}
			file1 << endl;
		}
		file1 << endl;
		

		for(int k=0; k<nk; k++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int i=0; i<ni; i++)
				{
					file1 << zgrid[k] << "\t";
				}
				file1 << endl;
			}
			file1 << endl;
		}
		file1 << endl;


		for(int k=0; k<nk; k++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int i=0; i<ni; i++)
				{
					index = i*nj*nk + j*nk + k;
					file1 << ucell[index] << "\t";
				}
				file1 << endl;
			}
			file1 << endl;
		}
		file1 << endl;


		for(int k=0; k<nk; k++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int i=0; i<ni; i++)
				{
					index = i*nj*nk + j*nk + k;
					file1 << vcell[index] << "\t";
				}
				file1 << endl;
			}
			file1 << endl;
		}
		file1 << endl;


		for(int k=0; k<nk; k++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int i=0; i<ni; i++)
				{
					index = i*nj*nk + j*nk + k;
					file1 << wcell[index] << "\t";
				}
				file1 << endl;
			}
			file1 << endl;
		}
		file1 << endl;


		for(int k=0; k<nk; k++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int i=0; i<ni; i++)
				{
					index = i*nj*nk + j*nk + k;
					file1 << pcell[index] << "\t";
				}
				file1 << endl;
			}
			file1 << endl;
		}
		file1 << endl;
    
    
		for(int k=0; k<nk; k++)
		{
			for(int j=0; j<nj; j++)
			{
				for(int i=0; i<ni; i++)
				{
					index = i*nj*nk + j*nk + k;
					file1 << zetacell[index] << "\t";
				}
				file1 << endl;
			}
			file1 << endl;
		}
		file1 << endl;


    /*for(k=0; k<nk; k++)
    {
        for(j=0; j<nj; j++)
        {
            for(i=0; i<ni; i++)
            {
                fprintf(fpt,"%lf ",qcrit[i][j][k]);
            }
            fprintf(fpt,"\n");
        }
        fprintf(fpt,"\n");
    }
    fprintf(fpt,"\n");*/
	}
    file1.close();
}

/*void Frame::plotRestart(Array2D& ucell,Array2D& vcell,Array2D& pcell,int counter,int ni,int nj,int iterations_per_cycle,double ttime,double restart_time)
{
    ofstream file1,file2;

    if(counter%iterations_per_cycle==0)
    {
        file1.open("RESTART_DATA.dat");

        file1<<ucell<<endl<<endl;
        file1<<vcell<<endl<<endl;
        file1<<pcell<<endl<<endl;
        file1.close();

        file2.open("RESTART_TIME.dat");
        file2<<ttime+restart_time;
        file2.close();
    }
}
*/


