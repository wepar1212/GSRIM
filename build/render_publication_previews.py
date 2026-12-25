"""Render every native chart and export format from one real snapshot.

Partial/diagnostic previews explicitly alter display state only; they are not
new simulations. Reference outputs remain separately labeled and copied for
repeatability. A machine-readable coverage/format audit accompanies previews.
"""
import argparse
import copy
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--snapshot',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--reference',type=Path)
    parser.add_argument('--baseline-renderer',type=Path,
                        help='Saved native_plot.py used only for matched visual comparisons')
    parser.add_argument('--comparison-before',type=Path,
                        help='Previously generated original-snapshot previews for a matched comparison sheet')
    args=parser.parse_args()
    os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication
    from PySide6.QtGui import QImage,QPainter,QColor,QFont
    from gsrim.plot_export import render,_load_offscreen_fonts
    from gsrim.native_plot import ScientificPlot
    from gsrim.output import PLOT_NAMES, PlotData, plot_from_snapshot, reference_plots
    from gsrim.plot_style import PALETTE
    app=QApplication.instance() or QApplication([]);_load_offscreen_fonts()
    folder=args.out;folder.mkdir(parents=True,exist_ok=True)
    state=json.loads(args.snapshot.read_text(encoding='utf-8'))
    coverage=[]
    def record(mode,language,display,files):
        coverage.append({'mode':mode,'language':language,'state':display,'files':[str(p) for p in files]})
    for language in ['en','zh']:
        for mode in PLOT_NAMES:
            files=[]
            for suffix in ['png','svg','pdf']:
                out=folder/f'{mode}-{language}.{suffix}'
                render(args.snapshot,out,mode,language)
                files.append(out)
            record(mode,language,'original snapshot',files)
        files=[]
        for suffix in ['png','svg','pdf']:
            path=folder/f'range-ions-only-{language}.{suffix}'
            render(args.snapshot,path,'range',language,ions_only=True);files.append(path)
        record('range-ions-only',language,'original snapshot',files)
    for status in ['partial','diagnostic']:
        current=copy.deepcopy(state)
        current['status']='paused' if status=='partial' else 'error'
        current['diagnostic_only']=status=='diagnostic'
        path=folder/f'{status}-fixture.json'
        path.write_text(json.dumps(current,ensure_ascii=False),encoding='utf-8')
        for mode in PLOT_NAMES:
            output=folder/f'{mode}-{status}.png'
            render(path,output,mode,'en',1600,1100)
            record(mode,'en',status+' display fixture; no new simulation',[output])
    plot=ScientificPlot();plot.set_data(None,language='en')
    path=plot.save(folder/'empty.png',1600,1100)
    record('empty','en','no snapshot',[path])
    # Actual data are used unchanged for small-window coverage. Long-label /
    # many-element cases below are explicitly synthetic display fixtures.
    layout_audits=[]
    def audit_layout(widget, path):
        layout=getattr(widget,'_last_layout',{})
        if 'plot' not in layout:return
        cw,ch=layout['canvas']
        boxes=[layout['title'],layout['plot'],layout['xlabel'],layout['ylabel_bounds'],*layout['statistics'],
               *[item[0] for item in layout['legend']],*layout['notes']]
        item={'file':str(path),'canvas':[cw,ch],'plot_height':layout['plot'].height(),
              'font_sizes':layout['font_sizes'],'geometry_within_canvas':all(
                  r.left()>=0 and r.top()>=0 and r.right()<=cw+.1 and r.bottom()<=ch+.1 for r in boxes),
              'legend_full_labels':[item[2] for item in layout['legend']],
              'legend_display_labels':[item[1] for item in layout['legend']]}
        layout_audits.append(item)
    small=folder/'small-window';small.mkdir(exist_ok=True)
    for language in ['en','zh']:
        for mode in PLOT_NAMES:
            plot.set_data(plot_from_snapshot(state,mode,language),
                          state.get('tracks') if mode=='tracks' else None,language)
            path=plot.save(small/f'{mode}-{language}.png',480,360)
            audit_layout(plot,path)
            record(mode,language,'original snapshot; 480x360 compact view',[path])
    baseline_class=None
    if args.baseline_renderer:
        spec=importlib.util.spec_from_file_location('gsrim._baseline_native_plot',args.baseline_renderer)
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        baseline_class=module.ScientificPlot
    stress=folder/'stress';stress.mkdir(exist_ok=True)
    for language in ['en','zh']:
        original=plot_from_snapshot(state,'range',language)
        long_labels=(['入射氦离子：完整原始分箱分布','硅元素反冲分布（第一与第二靶层）',
                      '氧元素反冲分布（第一靶层）','铝元素反冲分布（显示压力样例）',
                      '镁元素反冲分布（显示压力样例）','钙元素反冲分布（显示压力样例）',
                      '钠元素反冲分布（显示压力样例）','钾元素反冲分布（显示压力样例）',
                      '钛元素反冲分布（显示压力样例）','铁元素反冲分布（显示压力样例）'] if language=='zh'
                     else ['Incident helium ions: original histogram bins',
                           'Silicon recoil distribution across both target layers',
                           'Oxygen recoil distribution in the first target layer',
                           'Aluminium recoil distribution (display stress fixture)',
                           'Magnesium recoil distribution (display stress fixture)',
                           'Calcium recoil distribution (display stress fixture)',
                           'Sodium recoil distribution (display stress fixture)',
                           'Potassium recoil distribution (display stress fixture)',
                           'Titanium recoil distribution (display stress fixture)',
                           'Iron recoil distribution (display stress fixture)'])
        import math
        # Deliberately synthetic and uneven unsmoothed curves. No new simulation.
        values=[[((i+1)*.11)*(1+.8*math.sin(j*.23+i)) if 4<j<45+i else 0.
                 for j in range(len(original.x))] for i in range(10)]
        fixture=PlotData(
            title='多元素长标签分布：仅用于显示压力检查' if language=='zh'
                  else 'Multi-element depth distributions with long labels',
            x=original.x,series=[(label,values[i],PALETTE[i%len(PALETTE)],i<3)
                                for i,label in enumerate(long_labels)],
            xlabel=original.xlabel,ylabel='位移事件 / Å / 入射离子' if language=='zh'
                  else 'Displacement creation events / Å / incident ion',
            notes=['仅诊断：合成显示样例，非新物理计算。' if language=='zh'
                   else 'DIAGNOSTIC: synthetic display fixture; no new physical calculation.'],
            xmax=original.xmax,boundaries=original.boundaries,statistics=original.statistics)
        for width,height in [(2400,1700),(480,360),(640,480)]:
            for name,cls in [('after',ScientificPlot),('before',baseline_class)]:
                if cls is None:continue
                current=cls();current.set_data(fixture,language=language)
                path=current.save(stress/f'long-labels-{language}-{width}-{name}.png',width,height)
                audit_layout(current,path)
                files=[path]
                if width==2400 and name=='after':
                    for suffix in ['svg','pdf']:
                        files.append(current.save(path.with_suffix('.'+suffix),width,height))
                record('multi-element-long-labels',language,
                       f'synthetic display fixture; {width}x{height}; {name}',files)
        # PDF is rasterized by Poppler; SVG by Qt's actual vector renderer.
        from PySide6.QtSvg import QSvgRenderer
        svg=stress/f'long-labels-{language}-2400-after.svg'
        raster=QImage(1600,1133,QImage.Format.Format_ARGB32);raster.fill(QColor('white'))
        painter=QPainter(raster);QSvgRenderer(str(svg)).render(painter);painter.end()
        svg_raster=stress/f'svg-rendered-{language}.png'
        raster.save(str(svg_raster));raster_files=[svg_raster]
        poppler=shutil.which('pdftoppm')
        if poppler:
            subprocess.run([poppler,'-png','-singlefile','-scale-to','1600',
                            str(svg.with_suffix('.pdf')),str(stress/f'pdf-rendered-{language}')],check=True)
            raster_files.append(stress/f'pdf-rendered-{language}.png')
        record('multi-element-long-labels',language,'actual SVG/PDF rasterization for visual QA',raster_files)
    sources=[]
    if args.reference:
        archive=folder/'reference-source-files';archive.mkdir(exist_ok=True)
        for name in ['RANGE.txt','IONIZ.txt','PHONON.txt','VACANCY.txt','TDATA.txt']:
            source=args.reference/name
            if source.is_file():
                target=archive/name
                if source.resolve()!=target.resolve():shutil.copy2(source,target)
                sources.append({'source':str(source),'copy':str(target),'sha256':hashlib.sha256(source.read_bytes()).hexdigest()})
        for language in ['zh','en']:
            references=reference_plots(archive,language)
            for mode in PLOT_NAMES:
                data=references.get(mode)
                plot.set_data(data,language=language,empty_text=(
                    '参考文件夹没有此图表的数据' if language=='zh' else 'This reference folder has no data for this chart'))
                output=folder/f'reference-{mode}-{language}.png';plot.save(output,1600,1100)
                record(mode,language,'actual original reference' if data is not None else 'reference unavailable empty state',[output])
    sheet=QImage(1600,2835,QImage.Format.Format_ARGB32);sheet.fill(QColor('white'))
    painter=QPainter(sheet)
    for i,mode in enumerate(PLOT_NAMES):
        source=QImage(str(folder/f'{mode}-en.png')).scaled(800,567,Qt.AspectRatioMode.KeepAspectRatio,Qt.TransformationMode.SmoothTransformation)
        painter.drawImage((i%2)*800,(i//2)*567,source)
    painter.end();sheet.save(str(folder/'all-modes-contact-sheet.png'))
    if args.comparison_before and baseline_class:
        sheet=QImage(1600,1745,QImage.Format.Format_ARGB32);sheet.fill(QColor('white'))
        painter=QPainter(sheet);painter.setPen(QColor('#23303F'))
        header_font=QFont('Arial');header_font.setPixelSize(22);painter.setFont(header_font)
        painter.drawText(30,31,'0.4 baseline');painter.drawText(830,31,'0.5 refined layout')
        pairs=[('Same saved physical result',args.comparison_before/'range-en.png',folder/'range-en.png'),
               ('Ten long labels; synthetic display fixture',stress/'long-labels-en-2400-before.png',
                stress/'long-labels-en-2400-after.png'),
               ('480 x 360 compact view; same synthetic fixture',stress/'long-labels-en-480-before.png',
                stress/'long-labels-en-480-after.png')]
        header_font.setPixelSize(16);painter.setFont(header_font)
        for row,(caption,before,after) in enumerate(pairs):
            for col,path in enumerate([before,after]):
                current=QImage(str(path)).scaled(760,520,Qt.AspectRatioMode.KeepAspectRatio,
                                                Qt.TransformationMode.SmoothTransformation)
                if current.isNull():raise ValueError(f'Cannot read comparison image: {path}')
                painter.drawText(col*800+30,row*560+64,caption)
                painter.drawImage(col*800+20+(760-current.width())//2,row*560+76,current)
        painter.end();sheet.save(str(folder/'before-after-comparison.png'))
    audits=[]
    for path in folder.rglob('*.svg'):
        svg=ET.parse(path).getroot();ns={'s':'http://www.w3.org/2000/svg'}
        item={'file':str(path),'text_elements':len(svg.findall('.//s:text',ns)),
              'path_elements':len(svg.findall('.//s:path',ns)),
              'embedded_images':len(svg.findall('.//s:image',ns))}
        assert item['text_elements']>5 and item['embedded_images']==0,item
        audits.append(item)
    (folder/'coverage-matrix.json').write_text(json.dumps(coverage,ensure_ascii=False,indent=2),encoding='utf-8')
    (folder/'layout-audit.json').write_text(json.dumps(layout_audits,ensure_ascii=False,indent=2),encoding='utf-8')
    report={'snapshot':str(args.snapshot),'snapshot_sha256':hashlib.sha256(args.snapshot.read_bytes()).hexdigest(),
            'actual_simulation':{'status':state['status'],'completed':state['completed'],
            'engine_revision':state['engine_revision'],'failed_histories':state['stats']['failed_histories'],
            'max_energy_error_ev':state['stats']['max_energy_error_ev']},
            'modes':list(PLOT_NAMES),'coverage_rows':len(coverage),'preview_files':sum(len(r['files']) for r in coverage),
            'vector_audits':audits,'reference_files':sources,
            'display_fixtures_are_physical_benchmarks':False,
            'layout_geometry_all_within_canvas':all(a['geometry_within_canvas'] for a in layout_audits),
            'baseline_renderer':str(args.baseline_renderer) if args.baseline_renderer else None,
            'comparison_before':str(args.comparison_before) if args.comparison_before else None,
            'pdf_rasterizer':shutil.which('pdftoppm')}
    (folder/'export-validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in {'vector_audits','reference_files'}},ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
