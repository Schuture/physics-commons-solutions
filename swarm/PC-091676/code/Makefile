CXX ?= g++
CXXFLAGS ?= -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast
all: libscan.so libfield.so libpropagate.so libfeasible.so libdelay.so libbandgrad.so liblogbounds.so libtag.so libdrive.so

libscan.so: scan.cpp field.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -lquadmath -o $@

libfield.so: field.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -lquadmath -o $@

clean:
	rm -f libscan.so libfield.so libpropagate.so libfeasible.so libdelay.so libbandgrad.so liblogbounds.so libtag.so libdrive.so

libdelay.so: delay.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@

libpropagate.so: propagate.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -l:libfftw3.so.3 -o $@

libfeasible.so: feasible.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@

libbandgrad.so: bandgrad.cpp field.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -lquadmath -o $@

liblogbounds.so: logbounds.cpp
	$(CXX) -O3 -ftrapv -std=c++17 -Wall -fPIC -shared $< -o $@

libtag.so: tag.cpp field.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -lquadmath -o $@

libdrive.so: drive.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@
