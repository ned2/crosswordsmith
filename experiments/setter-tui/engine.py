"""SPIKE: client for server.pl. Knows nothing about Textual.

`submit` returns at once; the events for that request arrive through the
callback, on the reader thread. The last one is always `done` or `error`.
"""

from __future__ import annotations

import itertools
import json
import subprocess
import threading
from collections.abc import Callable
from pathlib import Path
from typing import Any

HERE = Path(__file__).parent
Event = dict[str, Any]
Callback = Callable[[Event], None]


class Engine:
    def __init__(self, dictionary: Path, workers: int = 4):
        self.dictionary, self.workers = Path(dictionary), workers
        self._ids = itertools.count(1)
        self._lock = threading.Lock()
        self._waiting: dict[int, Callback] = {}
        self._proc: subprocess.Popen[str] | None = None

    def start(self) -> None:
        log = open(HERE / "data" / "engine.log", "a")
        self._proc = subprocess.Popen(
            ["swipl", "--stack-limit=4g", str(HERE / "server.pl"), "--", str(self.dictionary), str(self.workers)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log, text=True, encoding="utf-8",
        )
        log.close()
        threading.Thread(target=self._read, args=(self._proc,), daemon=True).start()

    def _read(self, proc: subprocess.Popen[str]) -> None:
        assert proc.stdout
        for line in proc.stdout:
            event = json.loads(line)
            with self._lock:
                last = event["event"] in ("done", "error")
                get = self._waiting.pop if last else self._waiting.get
                callback = get(event["id"], None)
            if callback:
                callback(event)
        with self._lock:  # the engine has gone: nobody may be left waiting
            left, self._waiting = self._waiting, {}
            if self._proc is proc:
                self._proc = None
        for job, callback in left.items():
            callback({"id": job, "event": "error", "message": "the engine stopped (see data/engine.log)"})

    def submit(self, op: str, callback: Callback, **args: Any) -> int:
        """Send a request. Starts the engine if it is not running."""
        if self._proc is None:
            self.start()
        job = next(self._ids)
        with self._lock:
            self._waiting[job] = callback
        self._send({"id": job, "op": op, **args})
        return job

    def cancel(self, job: int) -> None:
        self._send({"id": next(self._ids), "op": "cancel", "job": job})

    def _send(self, request: Event) -> None:
        proc = self._proc
        if proc is None or proc.stdin is None:
            return
        try:
            with self._lock:
                proc.stdin.write(json.dumps(request) + "\n")
                proc.stdin.flush()
        except (BrokenPipeError, ValueError):
            pass  # _read sees the end of its output and tells everyone waiting

    def close(self) -> None:
        proc = self._proc
        if proc is None:
            return
        if proc.stdin:
            proc.stdin.close()
        try:
            proc.wait(5)
        except subprocess.TimeoutExpired:
            proc.kill()
