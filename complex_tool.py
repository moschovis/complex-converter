"""Μετατροπή μιγαδικών: a+jb <-> r·e^(jθ).

Χρήση:
    python complex_tool.py            (διαδραστικά)
    python complex_tool.py "3+j4"     (μία μετατροπή)

Αναγνωρίζει αυτόματα τη μορφή:
    Καρτεσιανή: 3+4j, 3+j4, -2-j, j, 1.5-0.5i
    Πολική:     5e^j0.927, 5e^(j53.13°), 5*e^{-j pi/2}, 5∠53.13, 5<53.13, 2∠-90deg
Γωνία στο e^(jθ): ακτίνια, εκτός αν γράψεις ° ή deg.
Γωνία στο r∠θ: μοίρες, εκτός αν γράψεις rad. Δεκτά: pi, π (π.χ. pi/4, -3pi/4).

Στο a+jb -> πολική δίνει και ακριβή μορφή:
    μέτρο √c (ή k√c) αν υπάρχει, αλλιώς δεκαδικό·
    γωνία aπ/b αν υπάρχει, αλλιώς ±arctan(|b/a|) (με π ± για 2ο/3ο τεταρτημόριο).
"""
import cmath
import math
import re
import sys
from fractions import Fraction


def parse_angle(s, deg=False):
    s = s.strip().replace(" ", "")
    for suffix in ("°", "deg"):
        if s.endswith(suffix):
            s, deg = s[: -len(suffix)], True
            break
    if s.endswith("rad"):
        s, deg = s[:-3], False
    s = s.replace("π", "pi")
    # 3pi/4 -> 3*pi/4
    s = re.sub(r"(\d)(pi)", r"\1*\2", s)
    if not re.fullmatch(r"[0-9.+\-*/()pi]+", s):
        raise ValueError(f"μη έγκυρη γωνία: {s}")
    val = eval(s, {"__builtins__": {}}, {"pi": math.pi})
    return math.radians(val) if deg else float(val)


def parse_rect(s):
    s = s.replace(" ", "").replace("i", "j")
    # j4 -> 4j, -j2.5 -> -2.5j, j -> 1j
    s = re.sub(r"j(\d+\.?\d*(?:e[+-]?\d+)?)", r"\1j", s)
    s = re.sub(r"(^|[+-])j", r"\g<1>1j", s)
    return complex(s)


POLAR_EXP = re.compile(
    r"^\s*([+-]?\d*\.?\d+(?:e[+-]?\d+)?)?\s*\*?\s*e\s*\^\s*[({]?\s*([+-]?)\s*j\s*(.+?)\s*[)}]?\s*$"
)
POLAR_ANG = re.compile(r"^\s*([+-]?\d*\.?\d+)\s*∠\s*(.+)$")


def parse(text):
    """Επιστρέφει (z, 'polar' | 'rect')."""
    t = text.strip().replace("<", "∠")
    m = POLAR_ANG.match(t)
    if m:
        return cmath.rect(float(m.group(1)), parse_angle(m.group(2), deg=True)), "polar"
    m = POLAR_EXP.match(t)
    if m:
        r = float(m.group(1)) if m.group(1) else 1.0
        th = parse_angle(m.group(3))
        if m.group(2) == "-":
            th = -th
        return cmath.rect(r, th), "polar"
    return parse_rect(t), "rect"


def fmt(x):
    x = 0.0 if abs(x) < 1e-12 else x
    return f"{x:.6g}"


def nice_fraction(x, max_den=1000, tol=1e-9):
    """Fraction αν το x είναι ρητός με μικρό παρονομαστή, αλλιώς None."""
    f = Fraction(x).limit_denominator(max_den)
    return f if abs(float(f) - x) <= tol * max(1.0, abs(x)) else None


def frac_str(f):
    return str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"


def split_square(n):
    """n = k²·m με m ελεύθερο τετραγώνων: 8 -> (2, 2), 9 -> (3, 1), 10 -> (1, 10)."""
    k, m, i = 1, n, 2
    while i * i <= m:
        while m % (i * i) == 0:
            m //= i * i
            k *= i
        i += 1
    return k, m


def exact_mag(z):
    """Μέτρο σε ρίζα (√c, k√c, k√c/q) αν |z|² ρητός, αλλιώς δεκαδικό."""
    f = nice_fraction(z.real ** 2 + z.imag ** 2)
    if f is None:
        return fmt(abs(z))
    p, q = f.numerator, f.denominator
    k, m = split_square(p * q)  # √(p/q) = √(p·q)/q = k√m/q
    g = math.gcd(k, q)
    k, q = k // g, q // g
    if m == 1:
        num = str(k)
    else:
        num = f"√{m}" if k == 1 else f"{k}√{m}"
    return num if q == 1 else f"{num}/{q}"


def exact_angle(z):
    """Γωνία ως ±aπ/b αν υπάρχει, αλλιώς ±arctan(|b/a|) (π − … στο 2ο/3ο τεταρτ.)."""
    a, b = z.real, z.imag
    t = nice_fraction(cmath.phase(z) / math.pi, max_den=24)
    if t is not None:
        if t == 0:
            return ""
        n, d = abs(t.numerator), t.denominator
        ang = ("π" if n == 1 else f"{n}π") + ("" if d == 1 else f"/{d}")
        return ("-j" if t < 0 else "j") + ang
    ratio = abs(b / a)
    rf = nice_fraction(ratio)
    at = f"arctan({frac_str(rf) if rf is not None else fmt(ratio)})"
    sj = "-j" if b < 0 else "j"
    return f"{sj}·{at}" if a > 0 else f"{sj}(π − {at})"


def exact_polar(z):
    if abs(z) < 1e-12:
        return "0"
    mag, ang = exact_mag(z), exact_angle(z)
    if not ang:
        return mag
    return f"e^({ang})" if mag == "1" else f"{mag}·e^({ang})"


def to_rect(z):
    a, b = z.real, z.imag
    sign = "-" if b < 0 and abs(b) >= 1e-12 else "+"
    return f"{fmt(a)} {sign} j{fmt(abs(b))}"


def to_polar(z):
    r, th = abs(z), cmath.phase(z)
    sj = "-j" if th < 0 else "j"
    return (f"{fmt(r)}·e^({sj}{fmt(abs(th))})  [θ σε rad]\n"
            f"  = {fmt(r)}∠{fmt(math.degrees(th))}°\n"
            f"Ακριβής:    {exact_polar(z)}")


def convert(text):
    z, kind = parse(text)
    if kind == "rect":
        return "Πολική:     " + to_polar(z)
    return "Καρτεσιανή: " + to_rect(z)


def setup_console():
    """Κονσόλα Windows σε UTF-8, ώστε να φαίνονται ελληνικά και ∠."""
    if sys.platform == "win32":
        import ctypes
        ctypes.windll.kernel32.SetConsoleOutputCP(65001)
        ctypes.windll.kernel32.SetConsoleCP(65001)
    for stream in (sys.stdout, sys.stdin):
        try:
            stream.reconfigure(encoding="utf-8")
        except (AttributeError, ValueError):
            pass


def main():
    setup_console()
    if len(sys.argv) > 1:
        try:
            print(convert(" ".join(sys.argv[1:])))
        except (ValueError, SyntaxError, ZeroDivisionError) as e:
            print(f"Σφάλμα: {e}")
            sys.exit(1)
        return
    print("Δώσε a+jb ή r·e^(jθ) / r∠θ. Κενό ή q για έξοδο.")
    while True:
        try:
            line = input("> ").strip()
        except EOFError:
            break
        if line in ("", "q"):
            break
        try:
            print(convert(line))
        except (ValueError, SyntaxError, ZeroDivisionError) as e:
            print(f"Σφάλμα: {e}")


if __name__ == "__main__":
    main()
