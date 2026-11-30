from pathlib import Path
import json
from mmp_squeezed_pump import solve
v=Path(__file__).resolve().parent
# Pilot selected this center. All amplitudes and resolutions below keep it fixed.
scan=[solve(79,a,center=1.52) for a in (-16,-12,-10,-8,-6,-4,-2,0,2,4,6,8,10,12,16)]
compare=[solve(n,-8.,ratio,1.52) for n,ratio in ((79,.32),(119,.32),(159,.32),(239,.32),(159,.16))]
for x in compare:
 print('sites={sites:d} steps={steps:d} A={amplitude:g}: field={target_mean:.10g}, pump={pump_null:.10g}, total={total_mean:.10g}, RMS={target_sd:.10g}; work residual={max_energy_work_error:.8g}'.format(**x),flush=True)
chosen=compare[-2]
print('selected: work={work:.10g}; peak N_X={max_pump_occupation:.10g}; coherent displacement/noise ceiling={coherent_pump_quadrature_snr_upper:.10g}; later disjoint max={disjoint_later_max_total:.10g}; pre-cone pad={before_cone_pad:.10g}'.format(**chosen))
print('Maximum N_X over scan: {:.10g}'.format(max(x['max_pump_occupation'] for x in scan)))
(v/'pump-results.json').write_text(json.dumps(dict(scan=scan,refinement=compare,chosen=chosen,earlier_bit='NOT_DEMONSTRATED'),indent=2,allow_nan=False)+'\n','utf-8',newline='\n')
