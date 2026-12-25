"""A persistent, offline Plotly renderer. All browser calls stay on its worker thread."""

import base64
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack

from .junctions import PNG_WIDTH


class BrowserUnavailable(RuntimeError):
    pass


class Renderer:
    def __init__(self):
        self.stack = ExitStack()
        self.unavailable = None
        self.page = None

    def open(self):
        if self.unavailable:
            raise BrowserUnavailable(self.unavailable)
        try:
            from playwright.sync_api import Error, sync_playwright
        except ImportError as exc:
            self.unavailable = "requirements.txt の Playwright をインストールしてください。"
            raise BrowserUnavailable(self.unavailable) from exc
        from plotly.offline import get_plotlyjs

        playwright = self.stack.enter_context(sync_playwright())
        channel = os.environ.get("AG2_VIEWER_BROWSER")
        channels = (
            [channel]
            if channel
            else (["msedge", "chrome", None] if sys.platform == "win32" else [None, "chrome"])
        )
        for choice in channels:
            try:
                browser = playwright.chromium.launch(
                    channel=choice, headless=True, args=["--disable-background-networking"]
                )
                break
            except Error:
                continue
        else:
            self.unavailable = "Chrome / Edge または python -m playwright install chromium が必要です。"
            raise BrowserUnavailable(self.unavailable)
        self.stack.callback(browser.close)
        page = browser.new_page(offline=True)
        page.set_default_timeout(60000)
        page.add_script_tag(content=get_plotlyjs())
        self.page = page

    def png(self, payload, scale):
        if isinstance(payload, bytes):
            return payload  # Matplotlib overview
        try:
            if self.page is None:
                self.open()
            uri = self.page.evaluate(
                """async ({spec, width, scale}) => {
                const figure = JSON.parse(spec);
                const options = {format:'png', width, height:figure.layout.height, scale};
                let timer;
                try {
                    return await Promise.race([Plotly.toImage(figure, options),
                        new Promise((_, reject) => {
                            timer = setTimeout(() => reject(Error('PNG timeout')), 60000);
                        })]);
                } finally { clearTimeout(timer); }
            }""",
                dict(spec=payload, width=PNG_WIDTH, scale=scale),
            )
            return base64.b64decode(uri.split(",", 1)[1], validate=True)
        except Exception:
            self.close()
            raise

    def close(self):
        self.page = None
        self.stack.close()


class RenderWorker:
    """A single worker overlaps rendering with preparation of the next figure."""

    def __init__(self):
        self.renderer = Renderer()
        self.executor = ThreadPoolExecutor(max_workers=1)

    def submit(self, payload, scale):
        return self.executor.submit(self.renderer.png, payload, scale)

    def close(self):
        with self.executor:
            self.executor.submit(self.renderer.close).result()
