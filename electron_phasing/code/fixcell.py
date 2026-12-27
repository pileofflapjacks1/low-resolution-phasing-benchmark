import sys
from dxtbx.model.experiment_list import ExperimentListFactory
from cctbx import uctbx
from scitbx import matrix
e=ExperimentListFactory.from_json_file(sys.argv[1],check_format=False); c=e[0].crystal; U=matrix.sqr(c.get_U()); c.set_unit_cell(uctbx.unit_cell((41.4,18.7,22.6,90,90.5,90))); c.set_U(U); e.as_file(sys.argv[2])
