"""Inventory project Markdown, check local links and document-index coverage.

Dependency environments and distribution packages are outside this inventory.
Frozen result snapshots are inventoried but their old links are reported
separately, so a historical checkout is not edited to imitate today's source.
"""
import argparse
from collections import Counter
import hashlib
import html
import json
from pathlib import Path
import re
from urllib.parse import unquote, urlsplit

ROOT=Path(__file__).resolve().parents[1]
EXCLUDED={'.git','.venv','venv','node_modules','__pycache__','dist','site-packages',
          '.pytest_cache','.mypy_cache','clean-env','cpu-env'}


def project_markdown(root=ROOT):
    for path in sorted(root.rglob('*')):
        if path.is_file() and path.suffix.lower()=='.md' and not EXCLUDED.intersection(path.relative_to(root).parts):
            yield path


def role(path):
    rel=path.relative_to(ROOT).as_posix()
    if rel.startswith(('results/','data/srim-trim-34/')):
        return 'historical-copy'
    if rel.startswith(('research/','SRIM_TRIM_')):
        return 'research-snapshot'
    if path.name.startswith(('PRECISION_PHASE','PRECISION_R14_','PRECISION_R13_','PRECISION_R12_','PRECISION_R11_','PRECISION_R10_','PRECISION_2026-','RELEASE_','BENCHMARK_EVIDENCE_','BENCHMARK_V04_','BENCHMARK_V05_')):
        return 'acceptance-snapshot'
    return 'current'


def prose(text):
    """Ignore fenced code, whose examples are not document links/headings."""
    result=[];fence=None
    for line in text.splitlines():
        match=re.match(r'^\s*(`{3,}|~{3,})',line)
        if match:
            marker=match.group(1)
            if fence is None:
                fence=marker[0]
            elif marker[0]==fence:
                fence=None
            continue
        if fence is None:
            result.append(line)
    return '\n'.join(result)


def anchors(text):
    text=prose(text)
    result=set(re.findall(r'(?:id|name)\s*=\s*[\"\']([^\"\']+)',text,re.I))
    duplicates=Counter()
    for title in re.findall(r'^#{1,6}\s+(.+?)\s*#*\s*$',text,re.M):
        title=re.sub(r'\[([^\]]+)\]\([^)]+\)',r'\1',title)
        title=html.unescape(re.sub(r'<[^>]+>','',title)).lower()
        slug=re.sub(r'[^\w\-\s]','',title).replace(' ','-')
        n=duplicates[slug];duplicates[slug]+=1
        result.add(slug+(f'-{n}' if n else ''))
    return result


def destinations(text):
    text=prose(text)
    inline=re.findall(r'\[[^\]\n]*\]\(\s*(<[^>]+>|[^\s)]+)(?:\s+[\"\'][^)]*)?\s*\)',text)
    references=re.findall(r'^\[[^\]\n]+\]:\s*(<[^>]+>|\S+)',text,re.M)
    embedded=re.findall(r'(?:href|src)\s*=\s*[\"\']([^\"\']+)',text,re.I)
    return [x.strip('<>') for x in inline+references+embedded]


def local_target(source,destination):
    parsed=urlsplit(html.unescape(destination))
    if parsed.scheme or parsed.netloc:
        return None,None
    target=(source.parent/unquote(parsed.path)).resolve() if parsed.path else source.resolve()
    return target,unquote(parsed.fragment)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    files=list(project_markdown());inventory=[];errors=[];historical=[];checked=0
    for path in files:
        text=path.read_text(encoding='utf-8-sig',errors='strict')
        inventory.append({'path':path.relative_to(ROOT).as_posix(),'role':role(path),
            'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'bytes':path.stat().st_size})
        for destination in destinations(text):
            target,fragment=local_target(path,destination)
            if target is None:
                continue
            checked+=1;reason=None
            if not target.exists():
                reason='missing file or directory'
            elif fragment and target.is_file() and target.suffix.lower()=='.md':
                if fragment not in anchors(target.read_text(encoding='utf-8-sig')):
                    reason='missing Markdown anchor'
            if reason:
                item={'source':path.relative_to(ROOT).as_posix(),'destination':destination,'reason':reason}
                (historical if role(path)=='historical-copy' else errors).append(item)
    index=ROOT/'docs/README.md'
    indexed={local_target(index,x)[0] for x in destinations(index.read_text(encoding='utf-8-sig'))}
    uncovered=[str(p.relative_to(ROOT)).replace('\\','/') for p in files if p.resolve() not in indexed]
    report={'scope':'project Markdown; dependency environments and distribution packages excluded',
            'counts':dict(Counter(item['role'] for item in inventory)),
            'markdown_files':len(files),'local_links_checked':checked,
            'errors':errors,'historical_copy_link_issues':historical,
            'not_in_document_index':uncovered,'inventory':inventory}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k!='inventory'},ensure_ascii=False,indent=2))
    return 1 if errors or uncovered else 0


if __name__=='__main__':
    raise SystemExit(main())
