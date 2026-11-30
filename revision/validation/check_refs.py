"""Check every reference of refs.tex against its publisher record: Crossref for journal and book DOIs, DataCite for
arXiv and Zenodo DOIs. Compares first author, year, volume and first page with the entry. Writes a JSON and a
Markdown table. Usage: python3 check_refs.py <refs.tex> <out prefix>"""
import json, re, sys, time, urllib.request, urllib.parse

src = open(sys.argv[1]).read()
items = re.findall(r'\\bibitem\[[^\]]*\]\{([^}]*)\}\n(.*?)(?=\n\n|\n\\end)', src, re.S)
rows = []


def get(url):
    req = urllib.request.Request(url, headers={'User-Agent': 'refcheck/1.0'})
    return json.load(urllib.request.urlopen(req, timeout=40))


for key, text in items:
    text = ' '.join(text.split())
    m = re.search(r'https://doi\.org/(\S+?)\}', text)
    doi = m.group(1) if m else None
    first = re.match(r'\s*([^,]+?)\s+[A-Z]{1,4}[ ,]', text)
    first = first.group(1) if first else text.split(',')[0]
    yr = re.search(r'\((\d{4})[a-z]?\)', text); yr = yr.group(1) if yr else ''
    vp = re.search(r'\s(\d+):(\w?\d+)', text)
    vol, fp = (vp.group(1), vp.group(2)) if vp else ('', '')
    rec = {'key': key, 'doi': doi, 'entry_first_author': first, 'entry_year': yr, 'entry_volume': vol, 'entry_first_page': fp}
    try:
        if doi is None:
            rec['status'] = 'no DOI'
        elif doi.startswith('10.48550') or doi.startswith('10.5281'):
            r = get('https://api.datacite.org/dois/' + urllib.parse.quote(doi, safe=''))['data']['attributes']
            rec['record_first_author'] = (r['creators'][0].get('familyName') or r['creators'][0].get('name', '')) if r['creators'] else ''
            rec['record_year'] = str(r.get('publicationYear', ''))
            rec['record_title'] = r['titles'][0]['title'] if r.get('titles') else ''
            rec['source'] = 'DataCite'
        else:
            r = get('https://api.crossref.org/works/' + urllib.parse.quote(doi, safe='/()'))['message']
            a = r.get('author') or r.get('editor') or [{}]
            rec['record_first_author'] = a[0].get('family', a[0].get('name', ''))
            dp = (r.get('published-print') or r.get('published-online') or r.get('issued'))['date-parts'][0]
            rec['record_year'] = str(dp[0])
            rec['record_year_issued'] = str(r['issued']['date-parts'][0][0])
            rec['record_volume'] = r.get('volume', '')
            rec['record_first_page'] = (r.get('page') or r.get('article-number') or '').split('-')[0]
            rec['record_title'] = (r.get('title') or [''])[0]
            rec['source'] = 'Crossref'
        if doi:
            probs = []
            fa = rec['entry_first_author'].split()[-1].lower().replace('{', '').replace('}', '')
            ra = rec.get('record_first_author', '').lower()
            if fa not in ra.replace(' ', '-') and fa.replace('-', ' ') not in ra:
                probs.append('first author')
            if rec['entry_year'] and rec['entry_year'] not in (rec.get('record_year'), rec.get('record_year_issued')):
                probs.append('year')
            if rec.get('record_volume') and rec['entry_volume'] and rec['entry_volume'] != rec['record_volume']:
                probs.append('volume')
            if rec.get('record_first_page') and rec['entry_first_page'] and rec['entry_first_page'].lstrip('e') != rec['record_first_page'].lstrip('e'):
                probs.append('first page')
            rec['status'] = 'match' if not probs else 'check: ' + ', '.join(probs)
    except Exception as e:
        rec['status'] = f'lookup failed: {e}'
    rows.append(rec)
    time.sleep(0.25)
json.dump(rows, open(sys.argv[2] + '.json', 'w'), indent=1)
with open(sys.argv[2] + '.md', 'w') as f:
    f.write('| Key | DOI | Source | Record: first author, year, volume, first page | Status |\n|---|---|---|---|---|\n')
    for r in rows:
        f.write(f"| {r['key']} | {r['doi'] or ''} | {r.get('source', '')} | {r.get('record_first_author', '')}, {r.get('record_year', '')}, "
                f"{r.get('record_volume', '')}, {r.get('record_first_page', '')} | {r['status']} |\n")
print(sum(r['status'] == 'match' for r in rows), 'match of', len(rows))
for r in rows:
    if r['status'] != 'match':
        print(r['key'], '|', r['status'], '|', {k: r.get(k) for k in ('entry_first_author', 'entry_year', 'entry_volume', 'entry_first_page', 'record_first_author', 'record_year', 'record_year_issued', 'record_volume', 'record_first_page')})
