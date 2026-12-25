"""Write a compact English reading guide alongside the R14 evidence."""
import argparse
import base64
import json
from pathlib import Path
from string import Template

PAGE=Template("""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>GSRIM · Revision 14 · What changes the depth profile?</title>
<style>
*{box-sizing:border-box}html{color:#152e40;background:#f3f6f7;font:17px/1.56 system-ui,sans-serif}
body{margin:0}main{max-width:1060px;margin:auto;background:white;padding:40px clamp(20px,5vw,64px)}
header{border-top:4px solid #00786e;padding-top:19px}header div{display:flex;justify-content:space-between;gap:10px;flex-wrap:wrap}
header div,b.tag{font-weight:700;font-size:.77rem;color:#006b61;letter-spacing:.08em;text-transform:uppercase}
h1,h2,h3{line-height:1.15;letter-spacing:-.025em;text-wrap:balance}
h1{font-size:clamp(1.95rem,4.8vw,3.45rem);margin:.58em 0 .35em;max-width:27ch}
h2{font-size:1.66rem;margin-top:1.5em}h3{font-size:1.12rem;margin-bottom:.4em}
p{margin:.5em 0 1em;max-width:80ch}header p{font-size:1.12rem}
nav,footer{display:flex;flex-wrap:wrap;gap:6px 21px;font-size:.9rem;border-block:1px solid #ccd9de;padding:12px 0}
a{color:#165793;text-underline-offset:3px}a:hover{color:#006b61}
aside{padding:14px 19px;background:#eff8f6;border-left:4px solid #00786e;margin:1.35em 0}
figure{margin:0}img{display:block;width:100%;height:auto}
figcaption,small{color:#486276;font-size:.88rem}
table{border-collapse:collapse;width:100%;font-size:.94rem;line-height:1.4;font-variant-numeric:tabular-nums}
th,td{vertical-align:top;padding:.72em .55em;text-align:left;border-bottom:1px solid #d8e0e4}
th{background:#edf2f5;font-size:.87rem}td:first-child{font-weight:600;width:25%}
details{margin:1em 0;padding:1em;border:1px solid #d1dfe2;border-radius:7px}
summary{cursor:pointer;font-weight:650}details p{margin:.9em 0 0}
section{scroll-margin-top:15px}
@media(max-width:610px){html{font-size:16px}main{padding:20px 16px}header div{font-size:.68rem}
thead{display:none}tr,td{display:block}td:first-child{width:100%;background:#edf2f5}td:not(:first-child)::before{display:block;content:attr(data-label);font-size:.8rem;color:#006b61;font-weight:600}}
@media print{main{padding:0}html{font-size:11pt;background:white}nav,footer{display:none}h2,h3{break-after:avoid}tr,figure,aside{break-inside:avoid}}
</style></head>
<body><main>
<header><div><span>GSRIM &nbsp; / &nbsp; Research revision 14</span><span>23 December 2026</span></div>
<h1>What makes the simulated ion profile so wide?</h1>
<p>Rare collisions explain much of the shallow tail in simulated nitrogen implants. The evidence supports keeping the current physics while we check how the experiment measured that tail.</p></header>
<nav><a href="#nitrogen">Nitrogen in silicon</a><a href="#controls">Other materials</a><a href="#next">Next experiment</a><a href="analysis/summary.json">Results</a><a href="../../docs/PRECISION_R14_2026-12-23.md">中文报告</a></nav>
<section id="nitrogen">
<h2>One collision can shorten and turn a trajectory</h2>
<p>At 9 MeV, the simulated mean implantation depth was $mean nm, close to the published 7,250 ± 200 nm. The simulated standard deviation was $width nm. The published deconvolved fit gave 175 nm. The mean alone misses the discrepancy. <a href="https://www.mv.helsinki.fi/home/tahlgren/Ahlgren_Range_profiles_Appl_Surf_Science_90_1995_419.pdf#page=3">Ahlgren et al., Tables 1–2</a>.</p>
<aside>Of 80,000 incident ions, one reflected and 79,999 implanted. The $n shallow implants made up $frac% of the implants and contributed $var% of their squared deviations from the mean. Of those shallow ions, $hit transferred at least 100 keV in one collision.</aside>
<p>The shallow group stopped an average of $gap nm short of the full mean. At each ion’s largest collision, lost energy accounted for $loss nm of this difference and the change of direction accounted for $turn nm. Those are contributions along the recorded trajectories. Removing a collision would also change the rest of the path.</p>
<figure><img src="data:image/png;base64,$png" alt="Cumulative stopping depth, energy and deflection contributions, width and skewness for nitrogen implants in silicon. Depth selection reduces width across five energies while skewness still differs.">
<figcaption><a href="analysis/profiles.svg">Open full-size figure</a> · <a href="analysis/depth.csv">Five-energy data</a> · <a href="analysis/repeat.csv">New seeds</a></figcaption></figure>
<h3>Does the program sample too many hard collisions?</h3>
<p>For 100,000 incident ions across ten seeds, $obs had a transfer of at least 100 keV. A separate integration of the model’s scattering law along their paths gave $lo to $hi. The 500 keV check also agreed within sampling variation. The implementation is internally consistent on these tests. Both calculations assume the same atomic interaction. <a href="risk-path.json">Sampling checks</a>.</p>
<h3>Could experimental selection account for the gap?</h3>
<p>Keeping depths beyond the published 6,440 nm crater floor brought the width to $cut nm. Skewness remained $skew against −0.29. Across five energies, simply dropping the shallowest 1% gave about the same apparent agreement in width as applying the five crater depths. Neither cut was applied to the score.</p>
<p>The experiment used a crystalline target and fitted a deconvolved distribution. The simulation used homogeneous, amorphous silicon. A depth cut alone cannot reproduce that experiment.</p>
</section>
<section id="controls"><h2>Other materials point to different causes</h2>
<p>The hydrogen and xenon comparisons below use the returned SRIM-2013.00 simulations. Their values are computational references. The experimental and geometric checks are labeled separately.</p>
<table><thead><tr><th>Case</th><th>What changed</th><th>What we learned</th></tr></thead><tbody>
<tr><td>1 keV hydrogen in silica</td><td data-label="Result">The original reflected fractions were 19.42% in GSRIM and 9.19% in SRIM. Nearly the entire net gap was at or above 250 eV exit energy.</td><td data-label="Meaning">On eight fresh seeds, changing just the existing stopping option shifted reflection from $h1% to $h2%. A large discrepancy remains.</td></tr>
<tr><td>100 keV hydrogen through aluminum</td><td data-label="Result">Removing energy-loss fluctuations reduced the transmitted energy width from $g21 to $g22 keV at 60° and from $g11 to $g12 keV at normal incidence.</td><td data-label="Meaning">The SRIM widths were 2.934 and 1.611 keV respectively. Agreement at 60° came at the expense of the normal-incidence result.</td></tr>
<tr><td>100 keV xenon in silicon</td><td data-label="Result">Tracking recoils gave identical primary records for 20,000 matched pairs. The two native reference means differed by 0.57 nm.</td><td data-label="Meaning">GSRIM recoil tracking did not cause this split. The native modes differed and each has one realization.</td></tr>
<tr><td>200 keV selenium in silicon carbide</td><td data-label="Result">The simulated width was 24.76 nm against a published 29.9 nm. <a href="https://repository.up.ac.za/server/api/core/bitstreams/d98dd0c6-551c-4b53-a9e0-5deec530f778/content#page=4">Experimental profile</a>.</td><td data-label="Meaning">The width gap has the opposite sign to nitrogen. Universal narrowing would make it worse.</td></tr>
<tr><td>150 keV argon through silicon carbide</td><td data-label="Result">The simulated exit mean rose from $ar1 to $ar2 keV with a 0.4° acceptance cone. Just 230 of 400,000 incident ions were selected.</td><td data-label="Meaning">Geometry sensitivity only. We assumed a 10° tilt. The paper uses a fitted peak and its data already appear in the stopping compilation. <a href="https://uu.diva-portal.org/smash/get/diva2%3A1984143/FULLTEXT01.pdf#page=2">Vomschee et al.</a></td></tr>
</tbody></table>
<p><small><a href="references/angle.csv">Exit spectra by angle</a> · <a href="controls/results.csv">Existing switches</a> · <a href="repeat-light/summary.json">Eight-seed checks</a> · <a href="foil-checked/response.json">Time and angle response</a></small></p></section>
<section id="next"><h2>Which experiment would change the decision?</h2>
<p>Prioritize independently calibrated, angle-resolved hydrogen reflection from silica around 1 keV. Measure absolute counts and exit energy, especially above 250 eV. For nitrogen, recover the original spectra and analysis window, then apply the same detector response and fitting steps to the simulation. Compare the mean, width, asymmetry and tail probabilities together before changing the scattering or stopping model.</p>
<details><summary>What changed in the program</summary><p>Primary logging is optional and off by default. It records exit direction and energy, total path, cumulative hard transfers and the largest single transfer. Offline observation can apply angular acceptance, a depth floor and a Gaussian resolution. Every original history remains available.</p>
<p>Across 22 frozen cases run twice, all 440,000 replayed histories matched Revision 13 in all 24 original fields and all saved track samples. The GPU suite passed 326 tests. The code and defaults governing transport are unchanged. This research build has no new accuracy rating.</p></details></section>
<footer><a href="verified-r14.json">Verification</a><a href="replay/comparison.json">Paired histories</a><a href="tests-gpu.log">GPU tests</a><a href="source-r14.zip">Research source</a></footer>
</main></body></html>""")


def main(base):
    doc=json.loads((base/'analysis/summary.json').read_text(encoding='utf8'))
    light=json.loads((base/'repeat-light/summary.json').read_text(encoding='utf8'))
    fresh=doc['repeat']['optical']
    tail=doc['repeat']['fresh_budget']
    risk=next(r for r in doc['risk'] if r['group']=='all' and r['threshold_keV']==100)
    def num(v,d=2):
        return f'{v:,.{d}f}'.replace('-','−')
    page=PAGE.substitute(mean=num(fresh['mean_nm'],1),width=num(fresh['sd_nm'],1),n=tail['n_shallow'],
        frac=num(100*tail['n_shallow']/tail['n']),var=num(tail['shallow_variance_pct'],1),
        hit=tail['shallow_T100'],gap=num(tail['shallow_depth_gap_nm'],0),
        loss=num(tail['gap']['peak_path_loss_nm'],0),turn=num(tail['gap']['peak_turn_loss_nm'],0),
        png=base64.b64encode((base/'analysis/profiles.png').read_bytes()).decode('ascii'),
        obs=num(risk['observed'],0),lo=num(risk['path_lower'],1),hi=num(risk['path_upper'],1),
        cut=num(fresh['selected_sd_nm'],1),skew=num(fresh['selected_skew']),
        h1=num(light['E05']['solid-local']['reflected_pct']),h2=num(light['E05']['auto']['reflected_pct']),
        ar1=num(doc['Ar_SiC']['None']['mean_keV']),ar2=num(doc['Ar_SiC']['0.4']['mean_keV']),
        **{'g'+k+j:num(light['G0'+k][mode]['exit_sd_keV'],3) for k in '12'
           for j,mode in [('1','condensed-bohr'),('2','condensed')]})
    (base/'index.html').write_text(page,encoding='utf8')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('base',type=Path)
    main(ap.parse_args().base)
