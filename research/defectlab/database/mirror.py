"""Run on an internet-connected machine to cache the starter catalog files."""
import json, urllib.request
from pathlib import Path
root=Path(__file__).resolve().parent
for r in json.loads((root/'catalog.json').read_text()):
    target=root/'files'/r['id']/r['file']
    target.parent.mkdir(parents=True,exist_ok=True)
    with urllib.request.urlopen(r['url'],timeout=60) as response:
        data=response.read()
    header=data.decode('ascii',errors='replace').splitlines()[3].split()
    if int(header[0])!=len(r['elements']) or set(header[1:])!=set(r['elements']):
        raise ValueError('Unexpected potential header: '+r['file'])
    target.write_bytes(data)
    print(target)
