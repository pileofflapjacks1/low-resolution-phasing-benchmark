"""ell.py run ex ey : common elliptical distortion put in the pixel size (same for all crystals)"""
import sys; from dials.array_family import flex; from dxtbx.model.experiment_list import ExperimentListFactory as E
r,ex,ey=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); src=sys.argv[4]; e=E.from_json_file('pr/%s/%s.expt'%(r,src),check_format=False); p=e[0].detector[0]; cx,cy=p.get_beam_centre_px(e[0].beam.get_s0()); o=p.get_origin(); a,b=.028*(1-ex),.028*(1-ey)
p.set_frame(p.get_fast_axis(),p.get_slow_axis(),(o[0]+cx*(p.get_pixel_size()[0]-a),o[1]-cy*(p.get_pixel_size()[1]-b),o[2])); p.set_pixel_size((a,b)); e.as_file('pr/%s/el.expt'%r); t=flex.reflection_table.from_file('pr/%s/%s.refl'%(r,src)); t.centroid_px_to_mm(e); t.as_file('pr/%s/el.refl'%r)
