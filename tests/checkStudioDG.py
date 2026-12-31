"""Exercise the real Studio page and the in-memory DG API on a loopback-only port."""
from http.server import ThreadingHTTPServer
from pathlib import Path
import shutil
import sys
import tempfile
import threading
from playwright.sync_api import sync_playwright

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'app'))
from boltzmannapp import server

with tempfile.TemporaryDirectory() as path, sync_playwright() as pw:
    server.Page.folder = path
    httpd = ThreadingHTTPServer(('127.0.0.1',0), server.Page)
    threading.Thread(target=httpd.serve_forever,daemon=True).start()
    base = 'http://127.0.0.1:%d' % httpd.server_port
    browser = pw.chromium.launch(executable_path=shutil.which('google-chrome'),headless=True,
                                 args=['--enable-unsafe-swiftshader'])
    page = browser.new_page()
    page.set_default_timeout(9000)
    page.on("pageerror",lambda e: print("::warning title=Page::"+str(e)[:300]))
    page.goto(base+'/')
    page.wait_for_selector('#scheme option[value="TENO7"]',state='attached')
    assert page.locator('#scheme option:enabled').count()==21
    page.select_option('#scheme','TENO7')
    page.select_option('#hs-mode','direct-unsplit')
    page.fill('#solver-tolerance','0.00001')
    page.select_option('#velocity-refinement','1.25')
    state = page.evaluate("[S.scheme,S.hs_mode,S.tolerance,S.velocities]")
    assert state == ['TENO7','direct-unsplit',1.e-5,1.25], state
    page.locator('input[name=m][value=Shakhov]').check()
    assert page.locator('#hs-settings').is_hidden()
    assert page.evaluate("S.hs_mode==='standard'")
    assert page.locator('a[href="/dg"]').count()==1
    page.goto(base+'/dg')
    for width in (390,1280):
        page.set_viewport_size(dict(width=width,height=820))
        page.select_option('#problem','wave' if width==390 else 'shock-tube')
        page.select_option('#degree','3' if width==390 else '1')
        page.click('#solve')
        page.wait_for_selector('#plot:visible')
        assert page.locator('#graph polyline').count()==1
        assert page.locator('#csv').get_attribute('href').startswith('blob:')
        assert page.evaluate('document.documentElement.scrollWidth <= innerWidth+1')
        assert 'balance' in page.locator('#stats').inner_text()
    browser.close()
    httpd.shutdown()
