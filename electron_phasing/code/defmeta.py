"""Crystals whose mdoc follows the movie in the archive: start tilt from file name; other values are identical in all 12 mdoc files read."""
import glob,json,os,time,subprocess
while True:
    for f in glob.glob('/home/user/ed/frames/*/meta.json'):
        d=os.path.dirname(f)
        if not os.path.exists(d+'/meta.mdoc'):
            t=json.load(open(f))['name'][:-4].split('_')[-1]; open(d+'/tmp','w').write('RotationRate = 0.016835\nDegreesPerSecond = 0.500012\nTiltAngle = %s\nCameraLength = 961.06\nSource = filename\n'%t); os.rename(d+'/tmp',d+'/meta.mdoc')
    if subprocess.run(['pgrep','-f','convert.py']).returncode: break
    time.sleep(5)
