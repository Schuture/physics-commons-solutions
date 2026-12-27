CXX = g++
CXXFLAGS = -O3 -fopenmp -std=c++17 -Wall -Wextra -Wno-unused-parameter
LDFLAGS = -Wl,--no-as-needed /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm

all: ebm_mhd ebm_fv1d

ebm_mhd: ebm_mhd.cpp
	$(CXX) $(CXXFLAGS) $< $(LDFLAGS) -o $@

ebm_fv1d: ebm_fv1d.cpp
	$(CXX) -O3 -std=c++17 -Wall -Wextra $< -lm -o $@

clean:
	rm -f ebm_mhd ebm_fv1d
