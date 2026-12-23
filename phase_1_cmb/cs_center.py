 
#!/usr/bin/env python3
"""cs_center.py — The single Cold Spot position used by every script.

Galactic coordinates, degrees, Planck PR3 native frame.

Measured: coldest 5-degree disc near the Cold Spot, found with cs_locate.py
at NSIDE=256 in Commander, NILC, SEVEM and SMICA (R3.00, 2048).
  Commander / NILC / SMICA: l=207.51, b=-57.59
  SEVEM:                    l=208.03, b=-57.59
The four maps share the same data, so their agreement is not four
independent measurements. Pixel size at NSIDE=256 is about 0.23 deg.

Catalog value (209.0, -57.0) is about 1 deg away; the disc mean there is
only 3-4 uK warmer, i.e. the cold floor is flat on that scale.
"""
import numpy as np
import healpy as hp

CS_L = 207.5
CS_B = -57.6

CS_CATALOG_L = 209.0
CS_CATALOG_B = -57.0

CS_SOURCE = "coldest 5deg disc, Planck PR3 x4 maps, NSIDE 256 (cs_locate.py)"

def cs_rotator():
    """Returns a Rotator that places the CS at (lon=0, lat=0) in the new frame."""
    r = hp.Rotator(rot=[CS_L, CS_B], deg=True)
    # Verify: CS should map to (theta=pi/2, phi=0) i.e. (lat=0, lon=0)
    th0 = np.pi/2 - np.radians(CS_B)
    ph0 = np.radians(CS_L)
    th, ph = r(th0, ph0)
    assert abs(th - np.pi/2) < 1e-6, f"CS not at equator: th={th:.6f}"
    assert min(abs(ph), abs(2*np.pi - ph)) < 1e-6, f"CS not at lon=0: ph={ph:.6f}"
    return r

if __name__ == "__main__":
    print(f"Cold Spot center: l={CS_L}, b={CS_B}")
    print(f"Source: {CS_SOURCE}")
    print(f"Catalog (for reference): l={CS_CATALOG_L}, b={CS_CATALOG_B}")
    r = cs_rotator()
    print("Rotation verified: CS → (lon=0°, lat=0°)")
