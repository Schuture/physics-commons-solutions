CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra -fPIC -ffp-contract=off

all: libseries.so librect.so libjoint.so libtop.so

libseries.so: series.cpp
	$(CXX) $(CXXFLAGS) -shared $< -o $@

librect.so: rect.cpp
	$(CXX) $(CXXFLAGS) -shared $< -o $@

libjoint.so: joint.cpp
	$(CXX) $(CXXFLAGS) -shared $< -o $@

libtop.so: top.cpp
	$(CXX) $(CXXFLAGS) -shared $< -o $@

clean:
	rm -f libseries.so librect.so libjoint.so libtop.so

.PHONY: all clean

