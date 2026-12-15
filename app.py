"""Local-only HTTP server for MFA Design Studio."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse, json, threading, webbrowser
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from solver import solve, DEFAULT, BOUNDS, MATERIALS, SHAPES
from engineering import OPTIONS, BOARD, evaluate, board, optimize
ROOT=Path(__file__).resolve().parent
class Handler(BaseHTTPRequestHandler):
    def send(self, data, status=200, content_type='application/json'):
        if not isinstance(data,bytes): data=json.dumps(data,allow_nan=False).encode()
        self.send_response(status); self.send_header('Content-Type',content_type); self.send_header('Content-Length',str(len(data))); self.send_header('Cache-Control','no-store'); self.end_headers(); self.wfile.write(data)
    def do_GET(self):
        if self.path=='/api/config': self.send(dict(defaults=DEFAULT,bounds=BOUNDS,materials=MATERIALS,shapes=SHAPES,engineering=OPTIONS,board=BOARD,version="0.2")); return
        files={'/':('index.html','text/html; charset=utf-8'),'/studio.js':('studio.js','text/javascript; charset=utf-8'),'/engineering.js':('engineering.js','text/javascript; charset=utf-8'),'/style.css':('style.css','text/css; charset=utf-8')}
        if self.path not in files: self.send({'error':'Not found'},404); return
        name,kind=files[self.path]; self.send((ROOT/'web'/name).read_bytes(),content_type=kind)
    def do_POST(self):
        try:
            if self.headers.get('Content-Type','').split(';')[0]!='application/json': raise ValueError('JSON required')
            n=int(self.headers.get('Content-Length','0'))
            if not 0<n<=100000: raise ValueError('Invalid request size')
            body=json.loads(self.rfile.read(n)); settings=body.get('settings',{})
            if self.path=='/api/solve':
                r=solve(settings); r['engineering']=evaluate(r,body.get('engineering')); self.send(r); return
            if self.path=='/api/board':
                r=solve(settings,False) if body.get('include_module',True) else None; self.send(board(body.get('board'),r,body.get('engineering'))); return
            if self.path=='/api/optimize':
                self.send(optimize(settings,body.get('engineering'),body.get('count',16),body.get('seed',42),body.get('objective','efficiency'),body.get('refine',True))); return
            if self.path=='/api/sweep':
                param=body['param']; values=body['values']
                if param not in ('frequency','gap','phase','current','pitch','curve','shape','material','mesh','padding') or not isinstance(values,list) or not 1<=len(values)<=24: raise ValueError('Invalid sweep (1–24 points)')
                rows=[]
                for v in values:
                    try:
                        r=solve(dict(settings,**{param:v}),False); rows.append(dict(value=v,metrics=r['metrics'],warnings=r['warnings']))
                    except ValueError as e: rows.append(dict(value=v,error=str(e)))
                self.send({'param':param,'rows':rows}); return
            self.send({'error':'Not found'},404)
        except (ValueError,KeyError,TypeError) as e: self.send({'error':str(e)},400)
        except Exception as e: self.send({'error':f'Solver failed: {e}'},500)

def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--port',type=int,default=8765); parser.add_argument('--no-browser',action='store_true'); a=parser.parse_args()
    server=HTTPServer(('127.0.0.1',a.port),Handler); url=f'http://127.0.0.1:{server.server_port}/'; print('MFA Design Studio:',url,flush=True)
    if not a.no_browser: threading.Timer(.4,lambda:webbrowser.open(url)).start()
    try: server.serve_forever()
    except KeyboardInterrupt: pass
    finally: server.server_close()
if __name__=='__main__': main()
