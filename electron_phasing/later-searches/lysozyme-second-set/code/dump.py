import sys,glob,numpy as np
from dials.array_family import flex; from dxtbx.model.experiment_list import ExperimentListFactory as E
for f in glob.glob('/home/user/ly/pr/r*/strong.refl'):
    d=f[:-12]; e=E.from_json_file(d+'/ip.expt',check_format=False)[0]; t=flex.reflection_table.from_file(f); p=e.detector[0]; np.savez(d+'/s.npz',x=np.array(t['xyzobs.px.value']),I=np.array(t['intensity.sum.value']),c=p.get_beam_centre_px(e.beam.get_s0()),K=1/e.beam.get_wavelength(),D=p.get_distance(),px=p.get_pixel_size()[0])
