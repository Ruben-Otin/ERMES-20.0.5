S-parameters of a rectangular waveguide port whose triangles have different areas
=================================================================================

WR-90 guide ( 22.86 x 10.16 x 100 mm ), 10 GHz, TE10 ports at both ends, EDG_2nd, direct solver, one thread.
The mesh is twice as fine at the two narrow walls as in the middle ( edges of 4 mm falling to 2 mm ).
Broad walls: PEC. Narrow walls: PEC in lossless/, an impedance wall ( sigma = 5.8e3 S/m, |E0| = 0 ) in lossy/.
The input files that both cases share are in common/. Only the EDG_2nd rectangular port is tested.

The attenuation constant is alpha = -ln( |S21| lossy / |S21| lossless ) / L on the same mesh.
Reference: alpha = Im( beta ) = 0.341324 Np/m, the exact value for an endless guide, from
    cot( kx a / 2 ) = i Zs kx / ( w mu0 ),  beta^2 = ( w / c )^2 - kx^2,  Zs = sqrt( mu0 / ( eps0 + i sigma / w ) ),
with time dependence exp( -i w t ). The two ends of the guide add 0.002 %.

    alpha                                   value          error
    ports summed without triangle areas     0.33279       -2.501 %
    ports summed with triangle areas        0.34138       +0.017 %

Run ( Python 3, no packages needed; about 5 s and less than 1 GB ):

    python check_te10_port_area.py <path to the ERMES executable>      ( python3 on most Linux systems )

It runs both cases in a temporary folder and returns 0 if the error of alpha is below 0.1 %, and 1 if not.
