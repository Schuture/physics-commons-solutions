// Separate records to check the fixed region defined in VALIDATION.md.
// Use the same detector and retain all the same supports and widths.
#define SCAN_LIBRARY
#include "scan.cpp"
int main(int argc, char** argv) {
    if (argc!=2) {std::cerr << "usage: confirm OUTPUT_PREFIX\n"; return 1;}
    scan::Output output(argv[1]);
    int offset=0;
    for (double h:{.5,.4,.6}) {
        for (int s=0;s<5;++s)
            output.path({.9995,h,1,false},"validation",882000+offset+s);
        offset+=100;
    }
    return 0;
}
