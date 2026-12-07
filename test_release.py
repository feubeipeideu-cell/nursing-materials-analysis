import json,unittest
from pathlib import Path
from validation import report

class ReleaseTests(unittest.TestCase):
    def test_peu_reference_import(self):
        data=json.loads(Path(__file__).with_name('peu_trajectory.json').read_text())
        result=report(data)
        self.assertEqual(result['data_status'],'合成/参考数据')
        self.assertEqual(result['summary'][0]['initial_bond_retention'],1)
        self.assertGreater(len(result['ether_sites']),0)
        self.assertEqual(result['ether_series'][0]['fraction'],1)
    def test_peu_reference_http(self):
        import threading,urllib.request
        from http.server import ThreadingHTTPServer
        from local_web import Handler
        with ThreadingHTTPServer(('127.0.0.1',0),Handler) as server:
            t=threading.Thread(target=server.serve_forever,daemon=True);t.start()
            try:
                with urllib.request.urlopen('http://127.0.0.1:'+str(server.server_port)+'/peu') as response:
                    self.assertEqual(len(json.load(response)['symbols']),138)
            finally: server.shutdown();t.join()
