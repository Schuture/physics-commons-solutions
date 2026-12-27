"""Generate exploration code for a bigger range of angular entries near the origin."""
from pathlib import Path
s=Path('files/seed2/wg3-lower2d/scripts/chords.cpp').read_text()
s=s.replace('constexpr I A=300000, kappa=259000;', 'I A=450000, shift=150000, kappa=259000, dc=500;')
s=s.replace('u<=220000','u<=250000')
s=s.replace('(T==36||T==92)','(T>=10 && T<=500)').replace('B<6*G&&','B<6*G&&').replace('80000000000LL','30000000000LL')
s=s.replace('return up(L(H)*G*max(I(0),y+B)', 'y-=shift;return up(L(H)*G*max(I(0),y+B)').replace('const I p=max(a,min(b,u/2));','const I p=max(a,min(b,shift+u/2))-shift;')
s=s.replace('for(I a=-m.B;','for(I a=shift-m.B;')
s=s.replace('((box.s>0?17050:3050)*G+2050*d)','(dc*G+dc*d)')
s=s[:s.index('// Bounds of the x boxes')]+r"""
int main(int argc, char**argv){
 I gap=atoi(argv[1]),T=atoi(argv[2]); A=atoi(argv[3]); shift=atoi(argv[4]);
 I p=atoi(argv[5]),d=atoi(argv[6]), mode=atoi(argv[7]), l=atoi(argv[8]),r=atoi(argv[9]),step=atoi(argv[10]),maxstep=atoi(argv[11]);
 dc=atoi(argv[12]);
 Major m(gap,T); Box group(l,r,1);
 std::cout<<"A="<<A<<" shift="<<shift<<" gap="<<gap<<" T="<<T<<" B="<<m.B<<" K="<<m.K<<std::endl;
 Tail tail(p,d,mode,group,m);
 bool ok=core(tail,group,m,step,maxstep,20);
 std::cout<<"ok="<<ok<<std::endl; return 0;
}
"""
Path('.tmp/try.cpp').write_text(s)
