MOLE = ../mole_C++

CXX ?= g++

INCPATH = -I$(MOLE)
CXXFLAGS = -O3 -fopenmp -DARMA_DONT_USE_WRAPPER
LIBS = -L$(MOLE) -lmole -lopenblas

ifdef ARMA
INCPATH += -I. -I$(ARMA)/include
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

all: test1 test2 test3 test4 test5 test6 test7 test8 test9 test10 test11 test12 test13 test14 test15 test16 test17 test18 run

test1: test1.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test1 test1.cpp $(LIBS)

test2: test2.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test2 test2.cpp $(LIBS)

test3: test3.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test3 test3.cpp $(LIBS)

test4: test4.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test4 test4.cpp $(LIBS)

test5: test5.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test5 test5.cpp $(LIBS)

test6: test6.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test6 test6.cpp $(LIBS)
test7: test7.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test7 test7.cpp $(LIBS)
test8: test8.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test8 test8.cpp $(LIBS)
test9: test9.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test9 test9.cpp $(LIBS)
test10: test10.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test10 test10.cpp $(LIBS)
test11: test11.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test11 test11.cpp $(LIBS)
test12: test12.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test12 test12.cpp $(LIBS)
test13: test13.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test13 test13.cpp $(LIBS)
test14: test14.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test14 test14.cpp $(LIBS)
test15: test15.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test15 test15.cpp $(LIBS)
test16: test16.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test16 test16.cpp $(LIBS)
test17: test17.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test17 test17.cpp $(LIBS)
test18: test18.cpp $(MOLE_DEPS)
	$(CXX) $(CXXFLAGS) $(INCPATH) -o test18 test18.cpp $(LIBS)

run: test1 test2 test3 test4 test5 test6 test7 test8 test9 test10 test11 test12 test13 test14 test15 test16 test17 test18
	LD_LIBRARY_PATH=../mole_C++ ./test1
	LD_LIBRARY_PATH=../mole_C++ ./test2
	LD_LIBRARY_PATH=../mole_C++ ./test3
	LD_LIBRARY_PATH=../mole_C++ ./test4
	LD_LIBRARY_PATH=../mole_C++ ./test5
	LD_LIBRARY_PATH=../mole_C++ ./test6
	LD_LIBRARY_PATH=../mole_C++ ./test7
	LD_LIBRARY_PATH=../mole_C++ ./test8
	LD_LIBRARY_PATH=../mole_C++ ./test9
	LD_LIBRARY_PATH=../mole_C++ ./test10
	LD_LIBRARY_PATH=../mole_C++ ./test11
	LD_LIBRARY_PATH=../mole_C++ ./test12
	LD_LIBRARY_PATH=../mole_C++ ./test13
	LD_LIBRARY_PATH=../mole_C++ ./test14
	LD_LIBRARY_PATH=../mole_C++ ./test15
	LD_LIBRARY_PATH=../mole_C++ ./test16
	LD_LIBRARY_PATH=../mole_C++ ./test17
	LD_LIBRARY_PATH=../mole_C++ ./test18

clean:
	rm -f test1 test2 test3 test4 test5 test6 test7 test8 test9 test10 test11 test12 test13 test14 test15 test16 test17 test18
