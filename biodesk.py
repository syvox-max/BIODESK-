#!/usr/bin/env python3
"""BioDesk: one screen for FastQC, fastp, Trimmomatic and Unicycler inside WSL."""
import gzip, json, os, secrets, shutil, signal, subprocess, sys, threading, time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

PORT = int(os.environ.get("BIODESK_PORT", "8765"))
TOKEN = secrets.token_urlsafe(16)
TOOLS = ["fastqc", "fastp", "trimmomatic", "unicycler"]
SEQ = (".fastq", ".fq", ".fasta", ".fa", ".fna", ".gz")
job = {"proc": None, "log": [], "status": "Ready", "out": ""}
lock = threading.Lock()


def listing(path):
    path = os.path.abspath(os.path.expanduser(path or "~"))
    items = []
    for e in os.scandir(path):
        try:
            if e.name.startswith("."):
                continue
            d = e.is_dir()
            if d or e.name.lower().endswith(SEQ):
                items.append({"name": e.name, "path": e.path, "dir": d,
                              "size": 0 if d else e.stat().st_size})
        except OSError:
            pass
    items.sort(key=lambda i: (not i["dir"], i["name"].lower()))
    return {"path": path, "parent": os.path.dirname(path), "items": items}


def preview(path):
    """Show the first lines, plus simple counts from the first 10,000 records."""
    opener = gzip.open if path.lower().endswith(".gz") else open
    head, n, bases, gc, kind = [], 0, 0, 0, None
    with opener(path, "rt", errors="replace") as f:
        i = 0
        while n <= 10000:
            line = f.readline(1_000_000)
            if not line:
                break
            line = line.rstrip("\n")
            if kind is None:
                kind = "FASTQ" if line.startswith("@") else "FASTA" if line.startswith(">") else "Other"
            if len(head) < 40:
                head.append(line[:200])
            seq = ""
            if kind == "FASTQ":
                if i % 4 == 0:
                    n += 1
                elif i % 4 == 1:
                    seq = line
            elif kind == "FASTA":
                if line.startswith(">"):
                    n += 1
                else:
                    seq = line
            elif i >= 40:
                break
            if n <= 10000:
                bases += len(seq)
                gc += sum(seq.upper().count(c) for c in "GC")
            i += 1
    info = f"Type: {kind or 'Empty'}"
    if bases:
        more = " (first 10,000 only)" if n > 10000 else ""
        info += f" | Sequences: {min(n, 10000)}{more} | Bases: {bases} | GC: {100 * gc / bases:.1f}%"
    return {"info": info, "text": "\n".join(head)}


def adapters():
    exe = shutil.which("trimmomatic")
    roots = [os.environ.get("CONDA_PREFIX", ""), "/usr"]
    if exe:
        roots.insert(0, os.path.dirname(os.path.dirname(exe)))
    for root in roots:
        share = os.path.join(root, "share")
        if not root or not os.path.isdir(share):
            continue
        for d in os.listdir(share):
            if d.startswith("trimmomatic"):
                for sub in ("adapters", ""):
                    p = os.path.join(share, d, sub, "TruSeq3-PE.fa")
                    if os.path.isfile(p):
                        return os.path.dirname(p)
    return None


def build(q):
    tool = q.get("tool")
    if tool not in TOOLS:
        raise ValueError("Unknown tool")
    if not shutil.which(tool):
        raise ValueError(f"{tool} is not installed (or run: conda activate bio)")
    r1, r2 = q.get("r1", ""), q.get("r2", "")
    for p in filter(None, (r1, r2)):
        if not os.path.isfile(p):
            raise ValueError("File not found: " + p)
    if not r1:
        raise ValueError("Choose Read 1 first")
    if r1 == r2:
        raise ValueError("Read 1 and Read 2 are the same file")
    base = os.path.abspath(os.path.expanduser(q.get("out") or "~/biodesk_results"))
    out = os.path.join(base, f"{tool}_{time.strftime('%Y%m%d_%H%M%S')}")
    threads = str(max(1, min(int(q.get("threads") or 2), os.cpu_count() or 1)))
    qual = str(int(q.get("quality") or 20))
    minlen = str(int(q.get("minlen") or 36))
    j = lambda name: os.path.join(out, name)
    if tool == "fastqc":
        cmd = ["fastqc", "-t", threads, "--outdir", out, r1] + ([r2] if r2 else [])
    elif tool == "fastp":
        cmd = ["fastp", "-w", str(min(int(threads), 16)), "-q", qual, "-l", minlen, "-i", r1,
               "-o", j("clean_R1.fastq.gz"), "-h", j("report.html"), "-j", j("report.json")]
        if r2:
            cmd += ["-I", r2, "-O", j("clean_R2.fastq.gz"), "--detect_adapter_for_pe"]
    elif tool == "trimmomatic":
        if r2:
            cmd = ["trimmomatic", "PE", "-threads", threads, "-phred33", r1, r2,
                   j("clean_R1.fastq.gz"), j("unpaired_R1.fastq.gz"),
                   j("clean_R2.fastq.gz"), j("unpaired_R2.fastq.gz")]
        else:
            cmd = ["trimmomatic", "SE", "-threads", threads, "-phred33", r1, j("clean_R1.fastq.gz")]
        if q.get("clip"):
            d = adapters()
            if not d:
                raise ValueError("Adapter files not found. Untick 'Remove adapters'.")
            fa = "TruSeq3-PE.fa" if r2 else "TruSeq3-SE.fa"
            cmd.append(f"ILLUMINACLIP:{os.path.join(d, fa)}:2:30:10")
        cmd += [f"SLIDINGWINDOW:4:{qual}", f"MINLEN:{minlen}"]
    else:
        cmd = ["unicycler", "-t", threads, "-o", out]
        cmd += ["-1", r1, "-2", r2] if r2 else ["-s", r1]
    return cmd, out


def watch(proc):
    for line in proc.stdout:
        with lock:
            job["log"].append(line)
            del job["log"][:-2000]
    code = proc.wait()
    with lock:
        job["status"] = "Finished" if code == 0 else f"Failed or stopped (code {code})"
        job["proc"] = None


def run(q):
    with lock:
        if job["proc"]:
            raise ValueError("A job is already running")
        cmd, out = build(q)
        os.makedirs(out)
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, errors="replace", start_new_session=True)
        job.update(proc=proc, log=["$ " + " ".join(cmd) + "\n"], status="Running", out=out)
    threading.Thread(target=watch, args=(proc,), daemon=True).start()
    return {"ok": True}


def stop():
    with lock:
        if job["proc"]:
            try:
                os.killpg(job["proc"].pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
    return {"ok": True}


PAGE = r"""<!doctype html><meta charset="utf-8"><title>BioDesk</title><style>
*{box-sizing:border-box}body{margin:0;height:100vh;display:grid;grid-template:48px 1fr/320px 1fr 340px;font:14px system-ui,sans-serif;background:#f4f6f8;color:#1d2733}
header{grid-column:1/4;background:#17324d;color:#fff;padding:12px 16px;display:flex;justify-content:space-between}
section{padding:12px;overflow:auto;border-right:1px solid #d5dbe1;min-height:0}
#mid{display:flex;flex-direction:column;gap:8px}pre{margin:0;padding:10px;overflow:auto;background:#fff;border:1px solid #d5dbe1;flex:1;min-height:0;font-size:12px}
#log{background:#111a22;color:#d8e6d8;white-space:pre-wrap}
input,select,button{font:inherit;padding:6px;border:1px solid #b8c1ca;border-radius:4px;background:#fff}
input:not([type=checkbox]),select{width:100%}label{display:block;margin:10px 0 3px;font-weight:600}
button{cursor:pointer}.main{background:#1769aa;color:#fff;border-color:#1769aa}
.f{padding:5px;cursor:pointer;border-radius:4px;word-break:break-all}.f:hover,.sel{background:#dcebf7}
</style>
<header><b>BioDesk</b><span id="tools"></span></header>
<section><b>Open file</b><div style="display:flex;gap:4px;margin:8px 0"><input id="path"><button onclick="ls($('path').value)">Go</button></div>
<button onclick="ls('~')">Home</button> <button onclick="ls('/mnt/c/Users')">Windows C:</button> <button onclick="ls(up)">Up</button><div id="files"></div></section>
<section id="mid"><div id="info">Click a file to open it.</div><pre id="view"></pre>
<div><b>Log:</b> <span id="status"></span> <span id="outdir"></span></div><pre id="log"></pre></section>
<section>
<button onclick="pick('r1')">Use open file as Read 1</button> <button onclick="pick('r2')" style="margin-top:4px">Use open file as Read 2</button>
<label>Read 1</label><input id="r1"><label>Read 2 (empty if single-end)</label><input id="r2">
<label>Tool</label><select id="tool"><option value="fastqc">FastQC (quality check)</option><option value="fastp">fastp (trim)</option><option value="trimmomatic">Trimmomatic (trim)</option><option value="unicycler">Unicycler (bacterial assembly)</option></select>
<label>Threads</label><input id="threads" type="number" value="2" min="1">
<label>Minimum quality (trimming)</label><input id="quality" type="number" value="20">
<label>Minimum read length (trimming)</label><input id="minlen" type="number" value="36">
<label><input id="clip" type="checkbox" checked> Remove adapters (Trimmomatic, TruSeq3)</label>
<label>Save results in</label><input id="out" value="~/biodesk_results">
<p><button class="main" onclick="start()">Run</button> <button onclick="api('stop',{})">Stop</button></p></section>
<script>
const T="__TOKEN__",$=i=>document.getElementById(i);let up="~",opened="";
async function api(a,b){const r=await fetch("/api/"+a,{method:b?"POST":"GET",headers:{"X-Token":T},body:b?JSON.stringify(b):null});const d=await r.json();if(d.error)throw Error(d.error);return d}
const fail=e=>alert(e.message);
async function ls(p){try{const d=await api("list?path="+encodeURIComponent(p));$("path").value=d.path;up=d.parent;$("files").replaceChildren(...d.items.map(i=>{const e=document.createElement("div");e.className="f";e.textContent=(i.dir?"📁 ":"📄 ")+i.name+(i.dir?"":"  ("+(i.size/1048576).toFixed(1)+" MB)");e.onclick=()=>{if(i.dir)return ls(i.path);document.querySelectorAll(".sel").forEach(x=>x.classList.remove("sel"));e.classList.add("sel");show(i.path)};return e}))}catch(e){fail(e)}}
async function show(p){$("info").textContent="Opening...";try{const d=await api("preview?path="+encodeURIComponent(p));opened=p;$("info").textContent=d.info;$("view").textContent=d.text}catch(e){$("info").textContent=e.message}}
function pick(i){if(opened)$(i).value=opened}
async function start(){const b={};for(const k of["r1","r2","tool","threads","quality","minlen","out"])b[k]=$(k).value.trim();b.clip=$("clip").checked;try{await api("run",b)}catch(e){fail(e)}}
async function poll(){try{const d=await api("status");$("status").textContent=d.status;$("outdir").textContent=d.out?"→ "+d.out:"";const l=$("log");if(l.textContent!==d.log){l.textContent=d.log;l.scrollTop=l.scrollHeight}}catch(e){$("status").textContent="BioDesk is not connected"}setTimeout(poll,1000)}
api("tools").then(d=>$("tools").textContent=Object.entries(d).map(([k,v])=>(v?"✔ ":"✘ ")+k).join("   "));ls("~");poll();
</script>"""


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def send(self, code, body, ctype="application/json"):
        data = body.encode() if isinstance(body, str) else json.dumps(body).encode()
        self.send_response(code)
        self.send_header("Content-Type", ctype + "; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def handle_any(self):
        url = urlparse(self.path)
        if self.headers.get("Host") not in (f"localhost:{PORT}", f"127.0.0.1:{PORT}"):
            return self.send(403, {"error": "Forbidden"})
        if self.command == "GET" and url.path == "/":
            return self.send(200, PAGE.replace("__TOKEN__", TOKEN), "text/html")
        if self.headers.get("X-Token") != TOKEN:
            return self.send(403, {"error": "Reload the page"})
        arg = parse_qs(url.query).get("path", [""])[0]
        try:
            a = url.path.removeprefix("/api/")
            if self.command == "POST":
                body = json.loads(self.rfile.read(int(self.headers.get("Content-Length", 0))) or "{}")
                res = run(body) if a == "run" else stop()
            elif a == "list":
                res = listing(arg)
            elif a == "preview":
                res = preview(arg)
            elif a == "tools":
                res = {t: bool(shutil.which(t)) for t in TOOLS}
            else:
                with lock:
                    res = {"status": job["status"], "out": job["out"], "log": "".join(job["log"])}
            self.send(200, res)
        except Exception as e:
            self.send(400, {"error": str(e)})

    do_GET = do_POST = handle_any


if __name__ == "__main__":
    server = ThreadingHTTPServer(("127.0.0.1", PORT), Handler)
    print(f"BioDesk is running. Open this in your browser: http://localhost:{PORT}\nPress Ctrl+C to close.")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        stop()
