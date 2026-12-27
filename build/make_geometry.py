"""Writes sources/geometry.csv. Frame: inches below (+) the gimbal centre unless the item says otherwise."""
import csv
MAN='https://archive.org/details/r-3896-1-technical-manual-engine-data-f-1-rocket-engine-31-mar-1967'
HR='http://heroicrelics.org/info/f-1/'
E22='R-3896-1 fig 2-22, PDF p148 '+MAN; L21='R-3896-1 fig 2-21 interface table, PDF p146 '+MAN
SV='R-3896-1 fig 2-21 sheet 1 side view, PDF p142 '+MAN; PV='R-3896-1 fig 2-21 sheet 2 plan, PDF p143 '+MAN
BARE=HR+'f-1-thrust-chamber/f-1-thrust-chamber-bare.jpg'; CUT=HR+'f-1-thrust-chamber/f-1-cut-away-thrust-chamber.jpg'
XS=HR+'f-1-injector/f-1-injector-x-sect-w-lox-dome.jpg'
F17='R-3896-1 fig 1-17, PDF p46 '+MAN; F19='R-3896-1 fig 1-19, PDF p48 '+MAN
mSV='scaled off side view at 8.45 px/in (300 dpi); scale set by 50.00 in pump offset (horizontal) and 150.00 in gimbal-to-joint (vertical), which agree to 0.1%; check: gimbal actuator pin reads 46.2 against printed 48.90'
mP='build/photo_scale.py: pinhole fit, 7 rings; scale from published 10:1 diameter; error = 2 sigma of 300 redraws of the reading error'
rows=[]
def r(*a): rows.append(a)
def pub(i,v,u,pm,s,m='printed'): r(i,v,u,pm,'published',s,m)
def mea(i,v,u,pm,s,m): r(i,v,u,pm,'measured',s,m)
def com(i,v,u,pm,s,m): r(i,v,u,pm,'computed',s,m)
# --- overall
pub('gimbal centre to nozzle extension exit',215.50,'in',0.5,E22,'printed envelope dimension; envelope = largest space the part may fill, so the metal can sit a little inside it')
pub('gimbal centre to extension joint (10:1 plane)',150.00,'in',0.5,E22,'printed envelope dimension')
com('nozzle extension length',65.50,'in',0.7,E22,'215.50 - 150.00')
pub('envelope diameter at exit',147.00,'in',0,E22); pub('envelope diameter at extension joint',125.00,'in',0,E22)
pub('envelope above gimbal centre at pump inlets',14.50,'in',0,E22); pub('envelope above gimbal centre at gimbal',9.00,'in',0,E22); pub('envelope above gimbal centre, body',3.50,'in',0,E22)
pub('envelope half height, pump side from engine axis',75.73,'in',0,E22); pub('envelope half width of power head',51.62,'in',0,E22)
com('overall length, all included',230.0,'in',0.5,E22,'14.50 + 215.50 = 230.0 in = 19.17 ft: this IS the 19.2 ft on PDF p25. It starts 14.5 in above the gimbal centre (stage-side pump inlet hardware) and ends at the extension exit')
com('overall width, all included',149.23,'in',0.5,E22,'75.73 + 147.00/2 = 149.2 in = 12.4 ft: this IS the "approximately 12.5 ft"')
com('length behind the NASA slide 18.4 ft',220.8,'in',2,'NASA slide figure; '+E22,'18.4 ft = 220.8 in = 215.5 below the gimbal centre + 5.3 above. Fits gimbal-seat top to exit, without pump inlet hardware. Our reading, not stated by NASA')
# --- nozzle
com('throat inner diameter',34.99,'in',0.01,'R-3896-1 PDF p207','sqrt(4*961.4/pi)'); com('10:1 inner diameter',110.6,'in',0.1,'R-3896-1 PDF p34, p207','area ratio'); com('16:1 inner diameter',139.9,'in',0.1,'R-3896-1 PDF p34, p207','area ratio; sits inside the 147.00 envelope with 3.5 in per side for the extension bands')
mea('gimbal centre to throat',58,'in',3,BARE+' ; '+CUT+' ; '+E22,'mean of four readings: 54.4 (photo splice plus published "approximately 30 in" to 3:1), 58 (ratio of throat-to-10:1 over throat-to-16:1 on the cutaway = 0.584), 58.5 (if the bell is a standard 80% length bell), 61 (outer diameter where the bell leaves the jacket). No document found prints it')
com('throat to 10:1 joint plane',92,'in',3,'rows above','150.00 - 58'); mea('throat to 10:1 tube ends',90,'in',3,BARE,'photo fit gives 93.2 if the splice is exactly 30 in below the throat; 92 less the 2 in return manifold gives 90')
com('throat to 16:1 exit',157.5,'in',3,'rows above','215.50 - 58; 80% of a 15 degree cone would be 157')
mea('throat to 3:1 splice',28,'in',3,BARE,'photo: splice band is 63.2 +/- 1.5 above the tube ends. Manual (PDF p34) says approximately 30; keep 30, it is inside the error')
mea('splice (3:1) to 10:1 tube ends',63.2,'in',1.5,BARE,mP+'; tube count seen to double under the second hat band')
mea('top of chamber body to 10:1 tube ends',130.2,'in',2,BARE,mP+'; check: heroicrelics gives about 11 ft (132 in), difference 1.4%')
mea('injector face to throat',37.5,'in',3,BARE+' ; '+XS,'58 - 17.5 (chamber top flange) - 3.1 (injector stands into the chamber)')
pub('chamber inner diameter',39,'in',1,HR+'f-1-injector.html','"about 39 inches exposed"; contraction ratio 1.24')
mea('jacket outer diameter',41.2,'in',0.7,SV,mSV); mea('jacket stiffening flange diameter',44.8,'in',1.3,BARE,mP); mea('jacket stiffening flange spacing',9.7,'in',0.7,BARE,mP)
mea('jacket lower edge below gimbal centre',66,'in',1.5,SV,mSV); mea('jacket lower edge above 10:1 tube ends',82.9,'in',1.7,BARE,mP)
mea('exhaust flame-shield rim diameter',119.6,'in',2,BARE,mP+'; fits inside the 125.00 envelope')
# --- bands
mea('hatbands, total count',20,'-',1,BARE,'3 flat straps + 11 hat-section bands + 6 flat straps, counted on the 1965 bare chamber; later chambers (built-up photo) replace the top 3 straps with an open lattice of doublers')
mea('hat-section bands, count',11,'-',1,BARE,'counted'); mea('hat-section bands, mean pitch',4.7,'in',0.5,BARE,'heights above tube ends from build/photo_scale.py BANDS')
mea('flat straps, lower, mean pitch',2.9,'in',0.4,BARE,'same')
mea('band heights above the 10:1 tube ends','79.7 75.7 71.6 | 68.7 63.2 58.4 53.4 48.5 43.3 38.3 34.1 29.7 25.7 21.6 | 17.6 14.8 11.7 8.4 5.4 2.9','in',1.5,BARE,'build/photo_scale.py; straps | hat bands | straps. Strap values are bottom edges, hat values the web line')
# --- head end
pub('injector outer diameter',44,'in',1,HR+'f-1-injector.html','"about 44 inches"; side view gives 43.4'); pub('injector thickness including baffles',8,'in',1,HR+'f-1-injector.html','"about 8 inches from back to face"; section drawing scales to 4.2 in without baffles')
mea('injector body thickness, no baffles',4.2,'in',0.5,XS,'155 px at 36.5 px/in, scale from 44 in flange and 39 in face (they differ by 4%)')
mea('injector-to-dome joint below gimbal centre',16.5,'in',1,SV,mSV); mea('chamber top flange below gimbal centre',17.5,'in',1,SV,mSV)
mea('lox dome height, joint to gimbal pad',6.3,'in',0.6,XS,'230 px at 36.5 px/in'); mea('lox dome gimbal pad diameter',22,'in',1.5,XS,'pad 695 to 1500 px')
mea('lox dome torus passage, height at inlet',5.6,'in',0.7,XS,'passage 200 to 390 px at 36.5 px/in, plus 0.4 in walls')
pub('dome bolts',64,'-',0,'R-3896-1 PDF p32','outer; plus 16 inner'); pub('gimbal bolts',8,'-',0,'R-3896-1 PDF p32')
mea('gimbal block flange width',16.8,'in',1,SV,mSV); mea('gimbal top above gimbal centre',3.3,'in',0.7,SV,mSV+'; envelope prints 3.50')
mea('fuel manifold tube outer diameter',5.9,'in',0.6,SV,mSV); mea('fuel manifold centreline radius',24.6,'in',0.8,SV,mSV); mea('fuel manifold centreline below gimbal centre',21.2,'in',1,SV,mSV)
# --- turbopump
pub('turbopump axis offset from engine axis',50.00,'in',0.15,L21); pub('lox inlet face relative to gimbal centre',-0.81,'in',0.15,L21,'0.81 in ABOVE the gimbal centre')
pub('lox inlet bore',16.12,'in',0,L21); pub('lox inlet bolt circle',18.50,'in',0,L21,'36 bolts 7/16-20')
pub('fuel inlet offset either side of pump axis',25.86,'in',0.36,L21); pub('fuel inlet face below gimbal centre',5.16,'in',0.18,L21); pub('fuel inlet bore',11.76,'in',0,L21,'flange OD 14.75, 40 bolts 5/16-24 on 13.250')
pub('lox impeller diameter',19.500,'in',0,'R-3896-1 PDF p119, p208'); pub('fuel impeller diameter',22.850,'in',0,'R-3896-1 PDF p120')
SP='NASA SP-8110 (NTRS 19740026132)'
mea('lox inducer tip diameter',15.0,'in',1.0,F17,'368 px at 24.1 to 25.0 px/in; must pass the 16.12 bore. NASA SP-8052 quotes a 300 ft/s inducer tip speed, which at 5,492 rpm would be only 12.5 in: unresolved')
mea('fuel inducer tip diameter',15.5,'in',1.5,F19,'275 px at 17.7 px/in')
pub('turbine pitch diameter, both rows',34.90,'in',0,SP+' table I p10, table IV p31','F-1 Mark 10 production; pitchline speed 840 ft/s at 5,490 rpm gives 35.07, agrees')
pub('turbine first rotor blades',119,'-',0,SP+' table IV p31','height 1.862 to 2.484 in, axial width 1.50'); pub('turbine second rotor blades',109,'-',0,SP+' table IV p31','height 3.683 to 4.223 in, axial width 1.50. enginehistory.org has the two counts the other way round')
pub('turbine nozzle vanes',61,'-',0,SP+' table IV p31','height 1.55, axial width 3.00'); pub('turbine stator vanes',130,'-',0,SP+' table IV p31','height 2.604 to 3.372, axial width 1.50; 10 segments (R-3896-4 fig 11), so 13 each')
com('turbine first rotor tip diameter',37.4,'in',0.2,SP,'34.90 + 2.484, shrouds extra'); com('turbine second rotor tip diameter',39.1,'in',0.2,SP,'34.90 + 4.223, shrouds extra. enginehistory.org prints 33 and 35 in; with 39.1 the outlet flange in fig 1-19 scales to 43.4 against 44.5 in the side view, with 35 it would be 38.3')
SF='scale 17.7 px/in at 170 dpi from the 39.1 in second rotor tip'
mea('shaft diameter, pump end to turbine end',2.9,'in',0.4,F17,'steps up to 4.5 +/- 0.4 at the turbine (fig 1-19); 6.1 over the sleeves'); mea('ball bearing pitch diameter',6.3,'in',0.7,F17,'155 px at 24.1 to 25.0 px/in')
mea('lox volute outer diameter',39,'in',1.5,SV,mSV); mea('lox volute centre below gimbal centre',8.2,'in',1,SV,mSV)
mea('fuel volute outer diameter',39.5,'in',1.5,SV,mSV); mea('fuel volute centre below gimbal centre',21.7,'in',1,SV,mSV)
mea('turbine manifold outer diameter over flange',44.5,'in',1.5,SV,mSV+'; manual says turbopump 4 ft diameter'); mea('turbine manifold top below gimbal centre',41.4,'in',1.2,SV,mSV); mea('turbine outlet flange below gimbal centre',60.7,'in',1.2,SV,mSV)
mea('turbine inlet torus tube diameter',5.9,'in',0.6,F19,SF); mea('turbine inlet torus centreline radius',16,'in',1,F19,SF)
com('turbopump length, lox inlet to turbine outlet',61.5,'in',1.3,SV,'60.7 + 0.81; manual p44 says 5 ft, 2.5% apart')
# --- ducts
pub('lox valve bore',8.0,'in',0,'R-3896-1 fig 1-22, PDF p51 (printed 1-21)','inlet and outlet; valve 30.0 long x 17.25 wide, 168 lb'); pub('fuel valve bore',6.0,'in',0,'R-3896-1 fig 1-22, PDF p51','16.0 long x 11.0 wide, 90 lb')
mea('lox high-pressure duct outer diameter',7.5,'in',0.7,SV,mSV+'; use the 8 in valve size'); mea('lox duct centreline below gimbal centre',8.2,'in',1,SV,mSV)
mea('fuel high-pressure duct outer diameter',5.7,'in',0.6,SV,mSV+'; use the 6 in valve size'); mea('fuel duct lowest centreline below gimbal centre',44.8,'in',1.2,SV,mSV)
mea('lox and fuel duct and valve lines, sideways from engine axis',41.5,'in',2,PV,'plan at 4.87 px/in (170 dpi), scale from the 51.72 in fuel inlet spacing')
pub('gas generator lox duct bore',1.5,'in',0,'R-3896-1 PDF p59'); pub('gas generator fuel duct bore',2.25,'in',0,'R-3896-1 PDF p59')
pub('gas generator envelope','18 x 24 x 28','in',0,'R-3896-1 PDF p54','220 lb')
# --- exhaust
pub('heat exchanger envelope diameter',43,'in',0,'R-3896-1 PDF p59','40 at the turbine, 24 at the exit'); pub('heat exchanger length',58,'in',0,'R-3896-1 PDF p59','side view reads 52.7 between flanges: envelope includes the tilt and flanges')
mea('heat exchanger exit below gimbal centre',113.4,'in',1.5,SV,mSV); mea('heat exchanger lower section tilt',8,'deg',2,SV,'angle of the bellows section flanges')
pub('exhaust manifold envelope section radius, inlet',13.50,'in',0,E22,'space claim'); pub('exhaust manifold envelope section radius, far end',7.00,'in',0,E22,'space claim')
mea('exhaust manifold section height, inlet side',21.5,'in',1.5,SV,mSV); mea('exhaust manifold section height, far side',9.7,'in',1,SV,mSV)
mea('exhaust manifold outer reach, inlet side',72.3,'in',1.5,SV,mSV); mea('exhaust manifold outer reach, far side',61.4,'in',1.5,SV,mSV)
mea('exhaust manifold inlet flange below gimbal centre',115.7,'in',1.5,SV,mSV); mea('exhaust manifold inlet bore',24,'in',1.5,SV,mSV+'; 25.7 over flange')
pub('exhaust manifold expansion joints',15,'-',0,'R-3896-1 PDF p36','omega joints')
# --- arms
pub('gimbal actuator pin, sideways',35.36,'in',0.14,L21,'both +/-X, and 35.36 away from the pump side: 50.0 in radius at 45 degrees'); pub('gimbal actuator pin below gimbal centre',48.90,'in',0.20,L21)
mea('turbopump outrigger pin below gimbal centre',39.2,'in',1.5,SV,mSV); mea('outrigger upper weld blocks below gimbal centre',33,'in',2,SV,mSV); mea('outrigger lower weld blocks below gimbal centre',59,'in',2,SV,mSV+'; the lower collar hides the throat')
with open('sources/geometry.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['item','value','unit','plus_minus','kind','source','method']); w.writerows(rows)
print(len(rows),'rows')
