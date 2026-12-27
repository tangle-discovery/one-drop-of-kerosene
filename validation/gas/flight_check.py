"""Two measured numbers from a flight, set against our thrust. Nothing here was used to tune the nozzle calculation.
Source: Saturn V Launch Vehicle Flight Evaluation Report AS-510 (Apollo 15), archive.org item saturn-v-launch-vehicle-flight-evaluation-report-as-510.
1. Table 5-1 (p5-5): thrust of the five F-1s, reconstructed from flight data at 35-38 s and reduced to standard sea level.
2. Table 2-II of the postflight trajectory (Boeing D5-15560-10): acceleration at outboard cutoff, 38.97 m/s2 (the flight report prints 3.97 g).
   Predicted = 4 F_vac (flow in flight/standard flow)/mass. Mass 832,551 kg is table 16-1 (p16-3). Stage flow at cutoff 1.0845e4 kg/s (+/-0.4 %) is read off
   figure 5-3 (p5-4). The engines ran above their standard flow then, because tank pressure and acceleration head raise the pump inlet pressures. Drag at 68 km ignored."""
import os,sys,json,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'..','..')); import spec
FL=[1527,1510,1510,1514,1497]; ACC=38.97; MASS=832551.; FLOW=1.0845e4
def run():
    n=json.load(open(os.path.join(HERE,'..','..','analysis','gas','results.json')))['nozzle']; k=[q for q in n if q.startswith('fv_shifting')][-1]; o={}
    for name,q in ((k,n[k]),('moc_160',n['moc_160'])):
        a=4*q['F_vac_lbf']*spec.LBF*(FLOW/4)/(spec.v('mdot_total')*spec.LBM)/MASS; m=float(np.mean(FL))
        o[name]=dict(sl_thrust_klbf=q['F_sl_lbf']/1e3,flight_mean_klbf=m,flight_sd_klbf=float(np.std(FL,ddof=1)),err_thrust_pct=100*(q['F_sl_lbf']/1e3/m-1),accel_pred=a,accel_measured=ACC,err_accel_pct=100*(a/ACC-1))
    json.dump(o,open(HERE+'/flight_check.json','w'),indent=1); return o
if __name__=='__main__': print(json.dumps(run(),indent=1))
