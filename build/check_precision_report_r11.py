"""Exercise the offline model selector and the R11 report in a real browser."""
import argparse
import json
from pathlib import Path

from playwright.sync_api import sync_playwright


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def check_selector(page, folder):
    require(page.locator('#ion option').count()==118 and page.locator('#target option').count()==118,'menu size')
    require(page.inner_text('#wd')=='48.3%' and page.inner_text('#energyLine')=='100 keV/u','Xe/Si')
    page.locator('#kev').fill('393.87')
    page.locator('#kev').press('Tab')
    require('IAEA' in page.inner_text('#source') and page.inner_text('#energyLine')=='3 keV/u','direct')
    page.locator('#presets button').nth(1).click()
    require(page.inner_text('#pairTitle')=='N → W' and '30 eV' in page.inner_text('#nuclearNote'),'30 eV')
    page.locator('#mass').fill('15')
    page.locator('#mass').press('Tab')
    page.locator('#kev').fill('15')
    page.locator('#kev').press('Tab')
    require(page.inner_text('#energyLine')=='1 keV/u' and page.inner_text('#wd')=='0.0%','isotope')
    page.locator('#slider').press('End')
    require(page.inner_text('#energyLine')=='25 MeV/u' and page.inner_text('#wd')=='58.7%','range end')
    page.locator('#presets button').nth(2).click()
    require('IAEA' in page.inner_text('#source') and '10 eV' in page.inner_text('#nuclearNote'),'He/Si')
    page.locator('#slider').press('Home')
    require('速度外推' in page.inner_text('#source'),'velocity anchor')
    page.locator('#plot').click(position={'x':420,'y':80})
    require('NIST' in page.inner_text('#source'),'NIST')
    page.locator('#presets button').nth(3).click()
    require(page.inner_text('#nuclear')=='ZBL 全程','N/Ti')
    page.locator('#presets button').nth(4).click()
    require(page.inner_text('#wd')=='—' and '解析' in page.inner_text('#source'),'Z>92')
    page.select_option('#ion','82')
    page.select_option('#target','3')
    require('图外' in page.inner_text('#support'),'Bi/Be')
    page.locator('#presets button').first.click()
    # The plotted curve and the runtime should use the same C1 interpolation.
    from gsrim.adaptive_stopping import load_selector, fractions
    import numpy as np
    u=np.linspace(0,np.log10(25.e6),51)
    for a,b in [(1,14),(11,8),(7,74),(54,14),(92,92)]:
        w=fractions(load_selector().weight,a,b,10.**u)
        js=page.evaluate('([i,j,x])=>x.map(t=>gate(s.weight[i][j],t))',[a-1,b-1,u.tolist()])
        np.testing.assert_allclose(w,js,atol=5.1e-8,rtol=0)
    require('NaN' not in page.locator('main').inner_html(),'invalid selector')


def check_report(page, folder):
    summary=json.loads((folder/'summary.json').read_text('utf8'))
    require(page.locator('#rows tbody tr').count()==34,'initial rows')
    links=set()
    for model,v in summary['trim'].items():
        page.select_option('#model',model)
        require(len(v['runs'])==2,model)
        for i,r in enumerate(v['runs']):
            page.select_option('#repeat',str(i))
            for val,n in [('pass',len(r['passed'])),('fail',34-len(r['passed'])),('all',34)]:
                page.select_option('#passing',val)
                require(page.locator('#rows tbody tr').count()==n,(model,i,val))
            for path in page.locator('a[href]').evaluate_all('links=>links.map(v=>v.getAttribute("href"))'):
                if not path.startswith('#'):
                    require((folder/path).is_file(),path)
                    if path.startswith('projects/'):
                        links.add(path)
    require(len(links)==118,'project files')
    require(page.locator('#examples a').count()==50,'nitrogen examples')
    page.locator('#examples a[href*="Ag-60"]').focus()
    require('80.00 nm' in page.inner_text('#cellDetail'),'measured depth example')
    for a,b in summary['cv'].items():
        page.select_option('#fold',a)
        for k,v in b.items():
            page.select_option('#subset',k)
            require(f"{v['adaptive']['median']:.2f}%" in page.inner_text('#cv'),(a,k))
            require(page.locator('#cv tbody tr').count()==6,'ablations')
        require(page.locator('#cvIon option').count()==53,'ion groups')
        for ion in ('N','H','Xe','U'):
            page.select_option('#cvIon',ion)
            page.select_option('#subset','all')
            expected=summary['projectiles'][a][ion]['all']
            require(f"{expected['adaptive']['p90']:.2f}%" in page.inner_text('#cv'),(a,ion))
            require(page.locator('#subset option').count()==len(summary['projectiles'][a][ion]),ion)
        page.select_option('#cvIon','all')
    for seed,n in summary['nitrogen'].items():
        page.select_option('#seed',str(seed))
        require(f"{n['joint']['all']['p90']:.2f}%" in page.inner_text('#nitrogen'),seed)
        require(page.locator('#metals .metal').count()==10,'targets')
    require('NaN' not in page.locator('main').inner_html(),'invalid metric')
    page.locator('#experiments').screenshot(path=folder/'experiments.png')


def main():
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--selector-only',action='store_true')
    ap.add_argument('--channel',default='msedge')
    args=ap.parse_args()
    with sync_playwright() as p:
        browser=p.chromium.launch(headless=True,channel=args.channel)
        page=browser.new_page(offline=True,viewport={'width':1320,'height':960})
        errors=[]
        page.on('pageerror',lambda err:errors.append(str(err)))
        for name in (['selector'] if args.selector_only else ['selector','index']):
            page.goto((args.out/(name+'.html')).resolve().as_uri())
            require(not errors,errors)
            page.screenshot(path=args.out/'preview.png')
            check_selector(page,args.out)
            if name=='index':
                check_report(page,args.out)
            for width in [1024,768,390,320]:
                page.set_viewport_size(dict(width=width,height=890))
                page.evaluate('window.scrollTo(0,0)')
                if width==390:
                    page.screenshot(path=args.out/'mobile.png')
                require(page.evaluate('document.documentElement.scrollWidth<=innerWidth'),('overflow',width))
            require(not errors,errors)
            page.set_viewport_size(dict(width=1320,height=960))
            print(name,'OK',flush=True)
        browser.close()


if __name__=='__main__':
    main()
