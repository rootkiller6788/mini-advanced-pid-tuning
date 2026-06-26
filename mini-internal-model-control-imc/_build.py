import os
BASE = os.path.dirname(os.path.abspath(__file__))

os.makedirs(os.path.join(BASE, "include"), exist_ok=True)
os.makedirs(os.path.join(BASE, "src"), exist_ok=True)
os.makedirs(os.path.join(BASE, "tests"), exist_ok=True)
os.makedirs(os.path.join(BASE, "examples"), exist_ok=True)
os.makedirs(os.path.join(BASE, "docs"), exist_ok=True)
os.makedirs(os.path.join(BASE, "demos"), exist_ok=True)
os.makedirs(os.path.join(BASE, "benches"), exist_ok=True)

total_lines = 0

def w(relpath, content):
    global total_lines
    fpath = os.path.join(BASE, relpath)
    with open(fpath, "w", encoding="utf-8") as f:
        f.write(content)
    lc = content.count("\n")
    if content and not content.endswith("\n"):
        lc += 1
    total_lines += lc
    print(f"  {relpath}: {lc} lines")

print("Building mini-internal-model-control-imc...")
