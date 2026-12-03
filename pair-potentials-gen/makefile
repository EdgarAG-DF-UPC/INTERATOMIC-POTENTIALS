CXX = g++
CXXFLAGS = -Wall -Wextra -Wshadow -O3 -Icpp/include

FC = gfortran
FFLAGS = -O3

# Directoris
CPP_DIR = cpp/src
F90_DIR = fortran/src

# --- Objectes Fortran ---
U_OBJS = $(F90_DIR)/Ulong.o $(F90_DIR)/Ushort.o

# --- Objectes C++ ---
CPP_SRCS = $(CPP_DIR)/create_tables.cpp $(CPP_DIR)/bisection.cpp $(CPP_DIR)/TTS.cpp $(CPP_DIR)/SBMILL.cpp
CPP_OBJS = $(CPP_SRCS:.cpp=.o)

# --- Regla per defecte (compila tots els executables) ---
all: tts.born.fx sbmill.born.fx tts.born.fx tts-sbmill.born.cx

# --- Executables Fortran ---
sbmill.born.fx: $(F90_DIR)/SBMILL_Born.f90
	$(FC) $(FFLAGS) $< -o $@

tts.born.fx: $(F90_DIR)/TTS_Born.f90 $(U_OBJS)
	$(FC) $(FFLAGS) $< $(U_OBJS) -o $@

$(F90_DIR)/%.o: $(F90_DIR)/%.f90
	$(FC) $(FFLAGS) -c $< -o $@

# --- Executable C++ ---
tts-sbmill.born.cx: $(CPP_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@

$(CPP_DIR)/%.o: $(CPP_DIR)/%.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# --- Utilitats ---
.PHONY: all clean move

clean:
	rm -f $(F90_DIR)/*.o $(CPP_DIR)/*.o *.o
	rm -f *.mod
	rm -f *.eam.alloy
	rm -f *.table
	rm -f *.fx
	rm -f *.cx

move:
	mkdir -p He-He Li-He Na-He K-He Rb-He Cs-He Pb-He
	-mv *HeHe* He-He/
	-mv *LiHe* Li-He/
	-mv *NaHe* Na-He/
	-mv *K#He* K-He/
	-mv *RbHe* Rb-He/
	-mv *CsHe* Cs-He/
	-mv *PbHe* Pb-He/
