"""Read-only CH1 DC input metering for a USB GW Instek GPP-3323."""

from __future__ import annotations

from dataclasses import dataclass
import math
from threading import Condition, Event, Thread
from time import perf_counter, sleep


@dataclass(frozen=True)
class Reading:
    t: float
    volts: float
    amps: float
    watts: float


def integrate(samples, start, end, events):
    """Integrate linearly interpolated readings over the exact host window."""
    if end <= start or events < 0 or not samples or samples[0].t > start or samples[-1].t < end:
        raise ValueError("expected a positive measurement window bracketed by readings")
    area = [0., 0., 0.]
    gap = 0.
    for a, b in zip(samples, samples[1:]):
        dt = b.t - a.t
        if dt <= 0:
            raise ValueError("meter timestamps must increase")
        left, right = max(start, a.t), min(end, b.t)
        if right <= left:
            continue
        gap = max(gap, dt)
        fraction = ((left-a.t) + (right-a.t)) / (2*dt)
        for i, (x, y) in enumerate(((a.volts, b.volts), (a.amps, b.amps), (a.watts, b.watts))):
            area[i] += (right-left) * (x + fraction*(y-x))
    duration = end-start
    n = sum(start <= s.t <= end for s in samples)
    return dict(board_gross_J=area[2], board_events=events,
                board_J_per_event=area[2]/events if events else None,
                board_W=area[2]/duration, board_V=area[0]/duration, board_A=area[1]/duration,
                board_window_s=duration, board_samples=n, board_max_gap_s=gap,
                board_coarse=n < 10 or gap > duration/5 or duration < 1.)


def _connect(port):
    try:
        import serial
        from serial.tools.list_ports import comports
    except ImportError as exc:
        raise RuntimeError("install ssafpga[meter] to use a GPP-3323") from exc
    matches = [p.device for p in comports() if (p.vid, p.pid) == (0x2184, 0x0057)
               and port.lower() in ("auto", p.device.lower())]
    if len(matches) != 1:
        raise RuntimeError(f"expected one GW Instek USB port for {port!r}, found {matches}")
    return serial.Serial(matches[0], 9600, timeout=1.2, write_timeout=1.)


class GPP3323:
    """Sample independently of the dispatcher. Never change outputs or setpoints."""

    def __init__(self, port="auto"):
        self.port = port
        self.samples = []
        self._changed = Condition()
        self._stop = Event()
        self._error = None
        self._thread = None
        self._identified = False

    def _ask(self, command):
        self._serial.write((command + "\r\n").encode("ascii"))
        line = self._serial.readline()
        if not line.endswith(b"\n"):
            raise RuntimeError(f"incomplete GPP-3323 reply to {command}")
        return line.decode("ascii").strip()

    def _read(self):
        before = perf_counter()
        line = self._ask(":MEASure1:ALL?")
        midpoint = (before + perf_counter())/2
        try:
            v, a, w = map(float, line.split(","))
        except ValueError as exc:
            raise RuntimeError(f"invalid CH1 reply {line!r}") from exc
        if not (0 < v <= 35 and 0 <= a <= 3.5 and math.isclose(v*a, w, abs_tol=.03, rel_tol=.02)
                and w >= 0):
            raise RuntimeError(f"invalid CH1 measurement {line!r}")
        return Reading(midpoint, v, a, w)

    def _sample(self):
        try:
            while not self._stop.wait(.05):
                point = self._read()
                with self._changed:
                    self.samples.append(point)
                    self._changed.notify_all()
        except Exception as exc:
            with self._changed:
                self._error = exc
                self._changed.notify_all()

    def __enter__(self):
        if self._stop.is_set() or self._thread is not None:
            raise RuntimeError("use a new meter for each connection")
        self._serial = _connect(self.port)
        try:
            sleep(.1)
            self._serial.reset_input_buffer()
            self.identity = self._ask("*IDN?")
            if self.identity.upper().split(",")[:2] != ["GW INSTEK", "GPP-3323"]:
                raise RuntimeError(f"unexpected meter {self.identity!r}")
            self._identified = True
            if self._ask(":OUTPut1:STATe?").upper() not in ("ON", "1"):
                raise RuntimeError("GPP-3323 CH1 is off")
            self.samples.append(self._read())
            self._thread = Thread(target=self._sample, name="GPP-3323", daemon=True)
            self._thread.start()
            return self
        except BaseException:
            self.__exit__(None, None, None)
            raise

    def measure(self, start, end, events):
        """Wait for the first sample after end, outside the timed window."""
        with self._changed:
            if not self._changed.wait_for(lambda: self._error or self.samples[-1].t >= end, timeout=3.):
                raise RuntimeError("GPP-3323 sample timeout")
            if self._error:
                raise RuntimeError("GPP-3323 sampling failed") from self._error
            samples = self.samples.copy()
        return dict(board_meter=self.identity, board_port=self._serial.port, board_channel=1,
                    **integrate(samples, start, end, events))

    def __exit__(self, *args):
        self._stop.set()
        try:
            if self._thread is not None and self._thread.ident is not None:
                self._thread.join()
            if self._identified:
                self._serial.write(b":SYSTem:LOCal\r\n")
                self._serial.flush()
        finally:
            self._serial.close()
