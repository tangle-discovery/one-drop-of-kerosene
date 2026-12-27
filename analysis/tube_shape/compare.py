"""Carry each throat answer up to the chamber barrel, where the 1964 painting shows cut tubes. Flat-sided tube, fixed stock perimeter."""
from math import pi
P=pi*1.09375
spare=lambda w:(P-pi*w)/2               # extra depth if all the stock perimeter is kept, in
wt=.63; wb=2*pi*20.3/178                # width at throat, at barrel (20.3 in to tube centres, near our 20 in wall), in
def barrel(D): return 1+(D-1)*wt/spare(wt)*spare(wb)/wb
for n,b in (('drop',(1.07,1.18,1.31)),('fill',(1.36,1.53,1.70)),('ceiling',(1+spare(wt)/wt,))):
    print(f"{n:8s} throat {[round(x,2) for x in b]} -> barrel {[round(barrel(x),2) for x in b]}")
print('painting, barrel: 1.7 +/- 0.35')
