"""Optional integration check: pip install playwright; install Chromium or set CHROMIUM_PATH."""
import os, subprocess, sys, time, urllib.request
from pathlib import Path
from playwright.sync_api import sync_playwright
root=Path(__file__).resolve().parents[1]
server=subprocess.Popen([sys.executable,str(root/'app.py'),'--port','18765','--no-browser'],cwd=root,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
try:
    for _ in range(100):
        try:
            urllib.request.urlopen('http://127.0.0.1:18765/api/config',timeout=.2).close(); break
        except OSError: time.sleep(.1)
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path=os.environ.get('CHROMIUM_PATH') or None,args=['--no-sandbox']); page=browser.new_page(viewport={'width':1440,'height':1000}); errors=[]; page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto('http://127.0.0.1:18765/'); page.wait_for_function("document.querySelector('#status').textContent.includes('Solution complete')")
        assert page.locator('#engMetrics .metric').count()==8
        page.locator('#customize').click(); assert page.locator('#p_shape').input_value()=='custom'
        page.locator('#p_custom_profile').fill('0, 1, 2, 1, 0'); page.locator('#run').click(); page.wait_for_function("document.querySelector('#status').textContent.includes('Solution complete')")
        page.locator('#boardRun').click(); page.wait_for_function("document.querySelector('#status').textContent.includes('Sizing complete')"); assert page.locator('#boardTable tr').count()==5
        page.locator('#optCount').fill('6'); page.locator('#optRun').click(); page.wait_for_function("document.querySelector('#status').textContent.includes('Search complete')"); assert page.locator('#optResults table').count()==2
        page.locator('#optResults button').first.click(); page.wait_for_function("document.querySelector('#status').textContent.includes('Solution complete')")
        page.locator('#sweepParam').select_option('shape'); page.locator('#sweep').click(); page.wait_for_function("document.querySelector('#status').textContent.includes('Sweep complete')")
        with page.expect_download() as dl: page.locator('#save').click()
        path=dl.value.path(); page.locator('#file').set_input_files(str(path)); page.wait_for_function("document.querySelector('#status').textContent.includes('Design loaded')")
        assert not errors,errors
        print('PASS: launch, initial field, graphical editor, custom solve, board sizing, search, apply result, sweep, design save/load; no JS page errors.')
        browser.close()
finally: server.terminate(); server.wait(timeout=10)
