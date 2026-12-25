import json,sys,urllib.request,urllib.parse
for d in sys.argv[1:]:
    u="https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode({"query":"DOI:\"%s\""%d,"format":"json","resultType":"core"})
    try:
        r=json.load(urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Mozilla/5.0"}),timeout=30))['resultList']['result'][0]
        print("##",d,r.get('pmcid'),r.get('title'),'\n',r.get('abstractText'),'\n')
    except Exception as e: print("##",d,e)
