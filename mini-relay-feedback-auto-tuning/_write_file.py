import sys,os
path=sys.argv[1]
content=sys.argv[2]
os.makedirs(os.path.dirname(path),exist_ok=True)
with open(path,"a") as f: f.write(content)
print("appended")