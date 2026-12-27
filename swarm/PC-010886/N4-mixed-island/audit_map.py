#!/usr/bin/env python3
"""Optional local browser tests. Requires Playwright with Chromium."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product,combinations
import json
from playwright.sync_api import sync_playwright
from decimal import Decimal
from argparse import ArgumentParser
import verify as v

def width(rect):
    return format(Decimal(rect[1]-rect[0])/Decimal(v.D),'f')
root=Path(__file__).resolve().parent
file=(root/"coverage.html").as_uri()
ap=ArgumentParser(description=__doc__)
ap.add_argument('--out',type=Path,help='optional screenshot directory')
ap.add_argument('--file',type=Path,help='override the local page under test')
ap.add_argument('--polygon',type=Path,help='exact polygon for the page under test')
args=ap.parse_args()
out=args.out
if args.file:file=args.file.resolve().as_uri()
if out:out.mkdir(parents=True,exist_ok=True)
with sync_playwright() as pw:
    b=pw.chromium.launch(headless=True,args=['--disable-gpu','--disable-dev-shm-usage','--disable-background-networking'])
    page=b.new_page(viewport={'width':1350,'height':940},device_scale_factor=1)
    errors=[]
    page.on("pageerror",lambda error:errors.append(error))
    page.goto(file)
    print("opened",page.title(),flush=True)
    canvas=page.locator("canvas")
    def shot(title,full=True):
        if out:page.screenshot(path=out/(title+".png"),full_page=full)
        print(title,page.locator("#state").inner_text(),page.locator("#width").inner_text(),flush=True)
    shot("cover-zoom")
    assert width(v.INNER) in page.locator("#width").inner_text()
    page.locator("#level").select_option("17")
    page.locator("#mesh").check()
    assert "higher orders" in page.locator("#context").inner_text()
    page.locator("#reset").click()
    assert "No full-cell exclusion"==page.locator("#state").inner_text()
    page.get_by_text("Initial box",exact=True).click()
    bb=canvas.bounding_box()
    x,y=bb['x']+.58*bb['width'],bb['y']+.31*bb['height']
    page.mouse.move(x,y)
    shot("cover-initial")
    assert "Excluded"==page.locator("#state").inner_text()
    page.mouse.click(x,y)
    assert 'pinned' in page.locator('#focus').inner_text().lower()
    page.mouse.move(x+100,y+100)
    assert 'pinned' in page.locator('#focus').inner_text().lower()
    page.mouse.wheel(0,-250)
    page.mouse.down()
    page.mouse.move(x+130,y+150,steps=3)
    page.mouse.up()
    page.get_by_text("Core box",exact=True).click()
    canvas.focus()
    page.keyboard.press("ArrowRight")
    page.keyboard.press("-")
    page.keyboard.press("+")
    page.get_by_text("Without scan",exact=True).click()
    assert width(v.PLAIN) in page.locator("#width").inner_text()
    shot("cover-plain")
    def compare_sections():
        p=args.polygon or root/'projection'/'polygon.json'
        poly=json.loads(p.read_text())
        C=poly['constraints']
        def exact(x,y):
            # Intersect all pairs of lines in the (r,u) square in
            # rational arithmetic, independently of display clipping.
            H=[(c+a*x+b*y,d,f) for c,a,b,d,f in C]
            vertices=set()
            for (p,a,b),(q,c,d) in combinations(H,2):
                t=a*d-b*c
                if not t:continue
                z,w=(b*q-d*p)/t,(c*p-a*q)/t
                if -1<=z<=1 and -1<=w<=1 and all(c+a*z+b*w<=0 for c,a,b in H):
                    vertices.add((z,w))
            return [(float(z),float(w)) for z,w in vertices]
        S,E=v.INNER[:2],v.INNER[2:]
        def center(t,w):return F(2*t-sum(w),w[1]-w[0])
        xy=[(F(i,6),F(j,6)) for i,j in product(range(-6,7),repeat=2)]
        xy.append((center(518148806,S),center(1412625280,E)))
        trial=page.evaluate('data=>data.map(([x,y])=>couplingData(x,y,0).P)',
                             [(float(x),float(y)) for x,y in xy])
        def close(A,B):
            return all(any(abs(x-z)+abs(y-w)<1e-7 for z,w in B) for x,y in A)
        nonempty=points=0
        for (x,y),actual in zip(xy,trial):
            target=exact(x,y)
            assert close(target,actual) and close(actual,target),(x,y,target,actual)
            if target:nonempty+=1
            points+=len(target)
        assert len(trial)==len(xy) and 0<nonempty<len(xy)
        print('Coupling sections vs rational intersection',len(xy),'samples',
              nonempty,'nonempty',points,'vertices',flush=True)
    def projection():
        page.locator('#show-joint').click()
        assert page.locator('#joint-panel').is_visible()
        assert page.locator('#level').is_disabled()
        assert 'Approx.' in page.locator('#r-bound').inner_text()
        page.locator('#at-ref').click()
        assert page.locator('#slice').is_checked()
        assert page.evaluate('section.length>=3')
        assert page.locator('#couplings').is_visible()
        assert page.locator('#ab-fill').get_attribute('d').startswith('M')
        assert page.locator('#ab-spot').get_attribute('d').startswith('M')
        assert '1.0518' in page.locator('#ab-a').inner_text() and '1.5324' in page.locator('#ab-b').inner_text()
        # At the reference ratio the reference point belongs to every
        # clipped inequality. Vertices of each slice stay inside all
        # inequalities to screen precision.
        got=page.evaluate("""()=>{
         let mx=-1,n=0,hits=0,empty=0;
         for(let i=0;i<=100;i++){
          const z=-1+i/50,P=slice(z);
          if(!P.length)empty++;
          else hits++;
          for(let [s,e] of P)for(let [a,b,c,d] of J.strip) {
           let v=a+b*centered(s,0)+c*centered(e,2)+d*z;
           mx=Math.max(mx,v);n++
          }
         }
         return [mx,n,hits,empty,J.strip.every(([a,b,c,d])=>a+b*centered(ref[0],0)+c*centered(ref[1],2)+d*J.r0<0)]
        }""")
        print('Projection slice checks',got,flush=True)
        assert got[0]<1e-7 and got[1]>0 and got[2]+got[3]==101 and got[4]
        initial=page.locator('#read-r').inner_text()
        page.locator('#ratio').focus()
        page.keyboard.press('Home')
        assert page.locator('#read-r').inner_text()!=initial
        page.locator('#at-ref').click()
        assert page.locator('#read-r').inner_text()==initial
        page.locator('#show-joint').click()
    has=page.locator('#show-joint').is_visible()
    if has:
        projection()
        compare_sections()
        shot('cover-conditional')
        page.locator('#slice').uncheck()
        shot('cover-projected')
    page.set_viewport_size({"width":396,"height":822})
    page.get_by_text("With ratio scan",exact=True).click()
    shot("cover-narrow")
    assert page.evaluate('document.documentElement.scrollWidth <= innerWidth')
    if has:
        projection()
        shot('cover-joint-mobile')
        assert page.evaluate('document.documentElement.scrollWidth <= innerWidth')
        page.get_by_text("Close-up",exact=True).click()
    print("page errors",errors,flush=True)
    assert not errors
    page.locator("#reset").click()
    assert width(v.INNER) in page.locator("#width").inner_text()
    assert page.locator("#state").inner_text()=="No full-cell exclusion"
    b.close()
    print("MAP TESTS PASSED")
