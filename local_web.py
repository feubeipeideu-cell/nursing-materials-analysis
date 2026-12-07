"""Loopback-only lightweight browser interface; no Streamlit required."""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import argparse,json
from urllib.parse import urlsplit
from pathlib import Path
from core import demo
from validation import report

PAGE=Path(__file__).with_name('interface.html')
class Handler(BaseHTTPRequestHandler):
    def send_bytes(self,status,content,mime):
        self.send_response(status); self.send_header('Content-Type',mime); self.send_header('Content-Length',str(len(content))); self.send_header('Cache-Control','no-store'); self.send_header('X-Content-Type-Options','nosniff'); self.end_headers(); self.wfile.write(content)
    def send_json(self,status,data):
        self.send_bytes(status,json.dumps(data,ensure_ascii=False,allow_nan=False).encode(),'application/json; charset=utf-8')
    def do_GET(self):
        if urlsplit(self.path).path=='/': self.send_bytes(200,PAGE.read_bytes(),'text/html; charset=utf-8')
        elif urlsplit(self.path).path=='/demo': self.send_json(200,demo())
        elif urlsplit(self.path).path=='/peu': self.send_bytes(200,Path(__file__).with_name('peu_trajectory.json').read_bytes(),'application/json; charset=utf-8')
        elif urlsplit(self.path).path in ('/pvc','/pdms'):
            key=urlsplit(self.path).path[1:]
            self.send_bytes(200,Path(__file__).with_name(key+'_reference.json').read_bytes(),'application/json; charset=utf-8')
        elif urlsplit(self.path).path=='/reference': self.send_bytes(200,Path(__file__).with_name('pu_reference.json').read_bytes(),'application/json; charset=utf-8')
        else: self.send_json(404,{'error':'路径不存在'})
    def do_POST(self):
        if urlsplit(self.path).path!='/analyze': return self.send_json(404,{'error':'路径不存在'})
        try:
            size=int(self.headers.get('Content-Length','0'))
            if not 0<size<=40_000_000: raise ValueError('请求大小无效')
            payload=json.loads(self.rfile.read(size)); result=report(payload['data'],float(payload['cutoff']),payload['confirm'])
            self.send_json(200,result)
        except (ValueError,TypeError,KeyError,IndexError,OverflowError) as e: self.send_json(400,{'error':str(e)})

def main():
    p=argparse.ArgumentParser(); p.add_argument('--port',type=int,default=8502); a=p.parse_args()
    with ThreadingHTTPServer(('127.0.0.1',a.port),Handler) as s:
        print(f'http://127.0.0.1:{a.port}',flush=True); s.serve_forever()
if __name__=='__main__': main()
