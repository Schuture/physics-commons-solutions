#!/usr/bin/env python3
"""Optional local interface test. Requires Playwright and Chromium."""
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

SUB = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SUB))
from worksheet import data, reduce_counts, reduce_five


def test_counts(page, obj, five):
    if five:
        samples = ([49829170,49824849,172351,172615,1015], [0,1,0,0,0],
                   [10**124,0,0,0,0], [0,0,100,0,95110783-100],
                   [0,0,0,101004813,0], [1111,0,0,99990000,101004814-99991111])
    else:
        samples = ([120000000,4400,-265,546000,819], [1,0,0,0,0],
                   [119944545,-4567,123,546123,810], [132455777,0,0,0,0],
                   [10**124,10**124-3,2,0,1], [55,0,0,0,55], [11,-11,0,0,0])
    for values in samples:
        expected = (reduce_five if five else reduce_counts)(values, obj)
        n = sum(values) if five else values[0]
        page.evaluate('''values => {
            (five?rawIds:ids).forEach((name,j)=>document.getElementById(name).value=values[j]);
            reduce();
        }''',list(map(str,values)))
        assert page.locator('#answers').is_visible()
        for i,betas in enumerate(expected['beta'],1):
            assert page.locator('#beta'+str(i)).inner_text() == '['+', '.join(betas)+']'
        for j,risk in enumerate(expected['risk_upper']):
            page.locator('#tol').set_checked(bool(j))
            s = page.locator('#risk').inner_text()
            assert risk in s
            table = obj['five'] if five else obj
            assert (n>=int(table['risk'][j]['n'])) == ('budget certifies' in s)
        assert not page.evaluate('document.documentElement.scrollWidth>window.innerWidth')
    page.locator('#clear').click()
    assert not page.locator('#answers').is_visible()
    page.locator('#example').click()
    if five:
        page.locator('#ap').fill('-1')
        assert not page.locator('#answers').is_visible()
        page.evaluate('rawIds.forEach(name=>document.getElementById(name).value="0");reduce();')
        assert not page.locator('#answers').is_visible()
    else:
        page.locator('#b').fill('-120000000')
        assert 'disjoint' in page.locator('#error').inner_text()


def main():
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled.')
    obj = data()
    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page()
        errors = []
        page.on('pageerror',lambda e: errors.append(str(e)))
        page.goto((SUB/'workbench.html').as_uri())
        for width in (1240,850,851,390,320):
            page.set_viewport_size(dict(width=width,height=840))
            for i,mode in enumerate(('quarter','tenth')):
                page.locator('#'+mode).click()
                for j, row in enumerate(obj['tables'][i]):
                    page.locator('.chartrow').nth(j).evaluate('(el)=>el.click()')
                    counts=page.locator('.num').all_inner_texts()
                    assert [s.replace(',','') for s in counts]==row['counts']
                    assert not page.evaluate('document.documentElement.scrollWidth>window.innerWidth')
        test_counts(page,obj,True)
        page.locator('#switch3').click()
        test_counts(page,obj,False)
        assert not errors, errors
        browser.close()
    print('Passed all chart cells at five viewport widths and both count recipes in Chromium.')


if __name__=='__main__':
    main()
