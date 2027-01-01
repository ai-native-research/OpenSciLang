from pathlib import Path
import csv,hashlib,sys,subprocess
folder=Path(sys.argv[1])
folder.mkdir(exist_ok=True)
for item in csv.DictReader(open(sys.argv[2])):
    p=folder/(item['page']+'.jpg')
    if not p.exists():
        subprocess.run(['curl','-fLsS','--retry','3',item['url'],'-o',str(p)],check=True)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=item['sha256']:
        raise ValueError(str(p))
print('Verified',folder)
