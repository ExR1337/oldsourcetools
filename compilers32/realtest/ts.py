import subprocess,sys,time,threading
# ts.py PROGRAM ARGS...: run it and print each piece of output with the time it came and the CPU time used
t0=time.time()
p=subprocess.Popen(sys.argv[1:],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,bufsize=0)
last=t0; line=b''
while True:
    c=p.stdout.read(1)
    now=time.time()
    if not c: break
    if now-last>0.7: print(f'   ... {now-last:6.1f} s nothing (at {now-t0:6.1f} s), after: {line.decode("latin1").strip()[-90:]}',flush=True)
    last=now
    if c in b'\r\n':
        line=b'' if line.strip()==b'' else line
        if line: prev=line
        line=b''
        continue
    line+=c
    if len(line)>4000: line=line[-200:]
p.wait(); print(f'   end at {time.time()-t0:.1f} s, exit {p.returncode}, last line: {line.decode("latin1")[-80:]}')
