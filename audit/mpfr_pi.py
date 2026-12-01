# floor(2^B pi) from MPFR through ctypes (independent of Arb); prints sha256 for comparison with pibridge13.out
import ctypes, sys, time, hashlib
from ctypes import byref, c_long, c_int, c_void_p, c_size_t
mpfr = ctypes.CDLL('/lib/x86_64-linux-gnu/libmpfr.so.6'); gmp = ctypes.CDLL('/lib/x86_64-linux-gnu/libgmp.so.10')
class mpfr_t(ctypes.Structure): _fields_ = [('prec', c_long), ('sign', c_int), ('exp', c_long), ('d', c_void_p)]
class mpz_t(ctypes.Structure): _fields_ = [('alloc', c_int), ('size', c_int), ('d', c_void_p)]
top = int(sys.argv[1]); B = 2*top + 1024; t = time.time()
x = mpfr_t(); mpfr.mpfr_init2(byref(x), c_long(B + 2))
mpfr.mpfr_const_pi.restype = c_int
inex = mpfr.mpfr_const_pi(byref(x), 3)                      # MPFR_RNDD
z = mpz_t(); gmp.__gmpz_init(byref(z)); mpfr.mpfr_get_z_2exp.restype = c_long
e = mpfr.mpfr_get_z_2exp(byref(z), byref(x)); assert e == -B and inex < 0, (e, inex)
gmp.__gmpz_sizeinbase.restype = c_size_t
nb = (gmp.__gmpz_sizeinbase(byref(z), 2) + 7)//8; buf = ctypes.create_string_buffer(nb); cnt = c_size_t()
gmp.__gmpz_export(buf, byref(cnt), 1, 1, 1, c_size_t(0), byref(z))
print('MPFR floor(2^%d pi): %d bytes, sha256 %s, %.0f s' % (B, cnt.value, hashlib.sha256(buf.raw[:cnt.value]).hexdigest(), time.time() - t))
