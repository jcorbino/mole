MOLE = ../mole_C++

CXX ?= g++

ifeq ($(DEBUG),1)
CXXFLAGS = -O0 -g
else
CXXFLAGS = -O3
endif
CXXFLAGS += -fopenmp -DARMA_DONT_USE_WRAPPER

INCPATH = -I. $(if $(ARMA), -I$(ARMA)/include) -I$(MOLE)

LIBS = -L$(MOLE) -lmole -lopenblas

ifdef ARMA
LIBS += -L$(ARMA) -Wl,-rpath,$(ARMA) -larmadillo
else
ifeq (,$(filter clean,$(MAKECMDGOALS)))
$(warning The path to Armadillo's library was not provided. I will look for it in the standard system directories.)
endif
endif

ifdef EIGEN
CXXFLAGS += -DEIGEN
INCPATH += -I$(EIGEN)
else
ifdef SUPERLU
LIBS += -L$(SUPERLU)/lib -Wl,-rpath,$(SUPERLU)/lib -lsuperlu
else
LIBS += -lsuperlu
endif
endif

# The library and its headers: a change to either rebuilds every program
MOLE_DEPS = $(wildcard $(MOLE)/*.h $(MOLE)/libmole.a $(MOLE)/libmole.so)

all: transport1D schrodinger1D maxwell1D elliptic1D elliptic2D vorticity2D amr_elliptic2D taylor_green_vortex \
     parabolic1D wave1D burgers1D hyperbolic1D elliptic3D wave2D maxwell2D \
     elliptic2DCurv elliptic2DCurvRobin elliptic3DCurv integration1D \
     amr_elliptic2D_conservative elliptic1DNonUniform

transport1D: transport1D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o transport1D transport1D.cpp $(LIBS)

schrodinger1D: schrodinger1D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o schrodinger1D schrodinger1D.cpp $(LIBS)

maxwell1D: maxwell1D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o maxwell1D maxwell1D.cpp $(LIBS)

elliptic1D: elliptic1D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o elliptic1D elliptic1D.cpp $(LIBS)

elliptic2D: elliptic2D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o elliptic2D elliptic2D.cpp $(LIBS)

vorticity2D: vorticity2D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o vorticity2D vorticity2D.cpp $(LIBS)

amr_elliptic2D: amr_elliptic2D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o amr_elliptic2D amr_elliptic2D.cpp $(LIBS)

amr_elliptic2D_conservative: amr_elliptic2D_conservative.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o amr_elliptic2D_conservative amr_elliptic2D_conservative.cpp $(LIBS)

taylor_green_vortex: taylor_green_vortex.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o taylor_green_vortex taylor_green_vortex.cpp $(LIBS)

parabolic1D: parabolic1D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o parabolic1D parabolic1D.cpp $(LIBS)

wave1D: wave1D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o wave1D wave1D.cpp $(LIBS)

burgers1D: burgers1D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o burgers1D burgers1D.cpp $(LIBS)

hyperbolic1D: hyperbolic1D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o hyperbolic1D hyperbolic1D.cpp $(LIBS)

elliptic3D: elliptic3D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o elliptic3D elliptic3D.cpp $(LIBS)

elliptic2DCurv: elliptic2DCurv.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o elliptic2DCurv elliptic2DCurv.cpp $(LIBS)

elliptic2DCurvRobin: elliptic2DCurvRobin.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o elliptic2DCurvRobin elliptic2DCurvRobin.cpp $(LIBS)

elliptic3DCurv: elliptic3DCurv.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o elliptic3DCurv elliptic3DCurv.cpp $(LIBS)

wave2D: wave2D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o wave2D wave2D.cpp $(LIBS)

maxwell2D: maxwell2D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o maxwell2D maxwell2D.cpp $(LIBS)

integration1D: integration1D.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o integration1D integration1D.cpp $(LIBS)

elliptic1DNonUniform: elliptic1DNonUniform.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o elliptic1DNonUniform elliptic1DNonUniform.cpp $(LIBS)

clean:
	rm -f transport1D schrodinger1D maxwell1D elliptic1D elliptic2D vorticity2D amr_elliptic2D taylor_green_vortex \
	      parabolic1D wave1D burgers1D hyperbolic1D elliptic3D wave2D maxwell2D \
	      elliptic2DCurv elliptic2DCurvRobin elliptic3DCurv integration1D amr_coarse.dat amr_fine.dat \
	      amr_elliptic2D_conservative amr_conservative_coarse.dat amr_conservative_fine.dat \
	      elliptic1DNonUniform
