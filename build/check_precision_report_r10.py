"""Exercise the local report with Playwright and an installed Chromium browser."""
import argparse
from pathlib import Path
from urllib.parse import unquote
import json

from playwright.sync_api import sync_playwright


def check(test,reason):
    if not test:
        raise AssertionError(reason)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--browser',type=Path,help='Path to a Chromium executable')
    args=ap.parse_args()
    summary=json.loads((args.out/'summary.json').read_text('utf8'))
    with sync_playwright() as p:
        browser=p.chromium.launch(headless=True,executable_path=args.browser)
        page=browser.new_page(viewport={'width':1400,'height':980},offline=True)
        errors=[]
        page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto((args.out/'index.html').resolve().as_uri())
        check(not errors,errors)
        check(page.locator('#cases tbody tr').count()==34,'initial cases')
        page.screenshot(path=args.out/'preview.png')
        for model,entry in summary['trim'].items():
            page.select_option('#variant',model)
            check(page.locator('#seed').is_disabled()==(len(entry['runs'])==1),model)
            for s in entry['runs']:
                if len(entry['runs'])==2:
                    page.select_option('#seed',str(s['seed']))
                for kind,n in [('fail',34-len(s['passed'])),('pass',len(s['passed'])),('ordinary',30),('all',34)]:
                    page.select_option('#subset',kind)
                    check(page.locator('#cases tbody tr').count()==n,(model,s['seed'],kind))
                for link in page.locator('a[href]').evaluate_all('a=>a.map(v=>v.getAttribute("href"))'):
                    if not link.startswith('#'):
                        check((args.out/unquote(link)).is_file(),link)
        for name in ('nmodel','hemodel','fold','domain'):
            for val in page.locator('#'+name+' option').evaluate_all('a=>a.map(v=>v.value)'):
                page.select_option('#'+name,val)
                if name=='nmodel' and val in ('merge','nlh'):
                    for seed in ('76231','41421'):
                        page.select_option('#nseed',seed)
                        key=val+('_76231' if seed=='76231' else '')
                        m=summary['experiments']['n15'][key]['all']['median']
                        check(f'{m:.2f}%' in page.locator('#nsummary').inner_text(),key)
                check('NaN' not in page.locator('main').inner_html(),name)
        page.locator('#map').scroll_into_view_if_needed()
        page.locator('#evidence').screenshot(path=args.out/'coverage.png')
        for i,j in [(118,118),(1,14),(8,11),(2,4),(92,92),(2,14)]:
            box=page.locator('#map').bounding_box()
            pos=lambda u:(34+(u-.5)*3.75)/489
            page.locator('#map').click(position={'x':pos(j)*box['width'],'y':pos(i)*box['height']})
            check([page.input_value('#'+s) for s in ('ion','target')]==[str(i-1),str(j-1)],(i,j))
            if (i,j)==(2,4):
                check('补表' not in page.inner_text('#psource'),'native He/Be low nodes')
        page.select_option('#ion','117')
        page.select_option('#target','117')
        check('Og → Og' in page.inner_text('#psource') and '通用 ZBL' in page.inner_text('#pnuclear'),'Og fallback')
        page.set_viewport_size({'width':390,'height':844})
        page.evaluate('window.scrollTo(0,0)')
        page.screenshot(path=args.out/'mobile.png')
        check(page.evaluate('document.documentElement.scrollWidth<=innerWidth'),'mobile overflow')
        check(not errors,errors)
        browser.close()
        print('OK: all variants, seeds, filters, links, matrix input, desktop and mobile')


if __name__=='__main__':
    main()
