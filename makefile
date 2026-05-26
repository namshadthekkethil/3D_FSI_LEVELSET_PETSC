CFLAGS     =
CPPFLAGS   =
LIBFILES   =
TARGET     = main
OBJFILES   = 3D.o	UnsteadyLoop.o	timer.o	Input.o	Initialisation.o	\
			 LevelSet.o	Frame.o	NavierStokes.o	PostProcess.o

CLEANFILES = $(TARGET)

include ${PETSC_DIR}/lib/petsc/conf/variables
include ${PETSC_DIR}/lib/petsc/conf/rules

all: $(TARGET)

$(TARGET) : $(OBJFILES)
	${CLINKER} -o $(TARGET) $(OBJFILES) ${PETSC_LIB}

	
