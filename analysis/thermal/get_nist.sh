#!/bin/sh
# Fetches the one table the cooling sums need and that is not ours to publish: n-dodecane at 9 MPa, 280 to 700 K, from the NIST Chemistry WebBook.
cd "$(dirname "$0")" && curl -fsS -A "Mozilla/5.0" -o n_dodecane_9MPa_nist.txt "https://webbook.nist.gov/cgi/fluid.cgi?Action=Data&Wide=on&ID=C112403&Type=IsoBar&Digits=5&P=9&THigh=700&TLow=280&TInc=20&RefState=DEF&TUnit=K&PUnit=MPa&DUnit=kg%2Fm3&HUnit=kJ%2Fkg&WUnit=m%2Fs&VisUnit=uPa*s&STUnit=N%2Fm" && wc -l n_dodecane_9MPa_nist.txt
