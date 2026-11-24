import json,urllib.parse,urllib.request
qs=['"HCC1395" AND ("neutral evolution" OR "neutrally evolving" OR "selective sweep" OR "clonal sweep")',
'"HCC1395" AND ("kataegis")','"HCC1395" AND ("mutational signature" OR "mutational signatures" OR "mutation signature")',
'"HCC1395" AND ("genetic drift" OR "clonal drift" OR "cell line evolution")','"HCC1395" AND ("mutation rate" AND "cell division")',
'"HCC1395" AND ("SBS3" OR "signature 3") ','"HCC1395" AND ("APOBEC")','TITLE:"HCC1395" AND ("evolution" OR "subclone" OR "clonal")','"HCC1395" AND ("in vitro evolution" OR "passage number")']
for q in qs:
    u='https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&pageSize=25&resultType=lite&query='+urllib.parse.quote(q)
    try:
        d=json.load(urllib.request.urlopen(u,timeout=40))
    except Exception as e:
        print('ERR',q,e);continue
    print('##',q,'hit',d.get('hitCount'))
    for r in d['resultList']['result'][:25]:
        print('  ',r.get('pubYear'),r.get('pmcid') or r.get('pmid') or r.get('id'),r.get('doi'),(r.get('title') or '')[:110])
