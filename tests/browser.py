"""Drive headless Chrome over its debugging pipe: run script, use the mouse, take screenshots. Standard library only."""
import base64
import json
import os
import select
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

MAC_CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"


def find_chrome():
    """$CHROME if set, else Chrome on macOS, else whatever Chrome or Chromium is on PATH (the CI runner)."""
    candidates = [os.environ.get("CHROME"), MAC_CHROME] + [shutil.which(n) for n in ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser")]
    for c in candidates:
        if c and Path(c).exists():
            return c
    sys.exit("No Chrome found: set CHROME to the browser binary.")


class Browser:
    """One page. `with Browser(width, height) as b: b.open(path); b.js("1 + 1")`"""

    def __init__(self, width=1440, height=1000, scale=1):
        self.profile = tempfile.mkdtemp(prefix="portal-test-")
        # Chrome cannot start its sandbox on a GitHub runner; the page under test is this repo's own local file
        flags = ["--headless=new", "--disable-gpu", "--no-first-run", "--hide-scrollbars"] + (["--no-sandbox"] if os.environ.get("CI") else [])
        read_cmd, self.out = os.pipe()
        self.inp, write_reply = os.pipe()

        def wire():   # Chrome reads commands on descriptor 3 and replies on 4
            a, b = os.dup(read_cmd), os.dup(write_reply)
            a, b = (os.dup(a) if a in (3, 4) else a), (os.dup(b) if b in (3, 4) else b)
            a, b = (os.dup(a) if a in (3, 4) else a), (os.dup(b) if b in (3, 4) else b)
            os.dup2(a, 3)
            os.dup2(b, 4)

        self.proc = subprocess.Popen([find_chrome(), *flags, "--remote-debugging-pipe", f"--user-data-dir={self.profile}", "about:blank"],
                                     preexec_fn=wire, close_fds=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.close(read_cmd)
        os.close(write_reply)
        self.n, self.buf, self.session = 0, b"", None
        page = next(t for t in self.send("Target.getTargets")["targetInfos"] if t["type"] == "page")
        self.session = self.send("Target.attachToTarget", targetId=page["targetId"], flatten=True)["sessionId"]
        self.send("Page.enable")
        self.resize(width, height, scale)

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.proc.terminate()
        self.proc.wait()
        os.close(self.out)
        os.close(self.inp)
        shutil.rmtree(self.profile, ignore_errors=True)

    def send(self, method, **params):
        self.n += 1
        msg = {"id": self.n, "method": method, "params": params}
        if self.session:
            msg["sessionId"] = self.session
        data = json.dumps(msg).encode() + b"\0"
        while data:
            data = data[os.write(self.out, data):]
        deadline = time.time() + 60
        while True:
            while b"\0" not in self.buf:
                if not select.select([self.inp], [], [], max(0, deadline - time.time()))[0]:
                    raise TimeoutError(method)
                chunk = os.read(self.inp, 1 << 20)
                if not chunk:
                    raise RuntimeError("Chrome closed")
                self.buf += chunk
            raw, self.buf = self.buf.split(b"\0", 1)
            reply = json.loads(raw)
            if reply.get("id") == self.n:
                if "error" in reply:
                    raise RuntimeError(f"{method}: {reply['error']}")
                return reply["result"]

    def resize(self, width, height, scale=1, touch=False):
        self.send("Emulation.setDeviceMetricsOverride", width=width, height=height, deviceScaleFactor=scale, mobile=touch)
        self.send("Emulation.setTouchEmulationEnabled", enabled=touch)

    def open(self, path):
        self.send("Page.navigate", url=path if "://" in str(path) else Path(path).resolve().as_uri())
        for _ in range(300):
            time.sleep(0.05)
            if self.js("document.readyState === 'complete' && location.href !== 'about:blank'"):
                return
        raise TimeoutError("page load")

    def js(self, code):
        """Value of an expression; a promise is awaited."""
        r = self.send("Runtime.evaluate", expression=code, awaitPromise=True, returnByValue=True)
        if "exceptionDetails" in r:
            d = r["exceptionDetails"]
            raise RuntimeError(d.get("exception", {}).get("description") or d["text"])
        return r["result"].get("value")

    def mouse(self, kind, x, y, **kw):
        self.send("Input.dispatchMouseEvent", type=kind, x=x, y=y, **kw)

    def move(self, x, y):
        self.mouse("mouseMoved", x, y)

    def click(self, x, y, times=1):
        self.move(x, y)
        for k in range(1, times + 1):
            self.mouse("mousePressed", x, y, button="left", buttons=1, clickCount=k)
            self.mouse("mouseReleased", x, y, button="left", clickCount=k)

    def drag(self, x0, y0, x1, y1, steps=8, release=True, modifiers=0):
        self.move(x0, y0)
        self.mouse("mousePressed", x0, y0, button="left", buttons=1, clickCount=1, modifiers=modifiers)
        for k in range(1, steps + 1):
            self.mouse("mouseMoved", x0 + (x1 - x0) * k / steps, y0 + (y1 - y0) * k / steps, button="left", buttons=1, modifiers=modifiers)
        if release:
            self.mouse("mouseReleased", x1, y1, button="left", clickCount=1, modifiers=modifiers)

    def swipe(self, x0, y0, x1, y1, steps=12):
        """One finger, on a page opened after resize(touch=True)."""
        self.send("Input.dispatchTouchEvent", type="touchStart", touchPoints=[{"x": x0, "y": y0}])
        for k in range(1, steps + 1):
            self.send("Input.dispatchTouchEvent", type="touchMove", touchPoints=[{"x": x0 + (x1 - x0) * k / steps, "y": y0 + (y1 - y0) * k / steps}])
            time.sleep(0.016)
        self.send("Input.dispatchTouchEvent", type="touchEnd", touchPoints=[])

    def shot(self, path, selector=None):
        """PNG of the whole page, or of one element."""
        box = self.js(f"(() => {{ const r = document.querySelector({json.dumps(selector or 'html')}).getBoundingClientRect(); return [r.x + scrollX, r.y + scrollY, r.width, r.height]; }})()")
        x, y, w, hh = box
        r = self.send("Page.captureScreenshot", format="png", captureBeyondViewport=True, clip={"x": x, "y": y, "width": w, "height": hh, "scale": 1})
        Path(path).write_bytes(base64.b64decode(r["data"]))
