"""Derive the 5 km visual margin for the moving camera, from the same GSI grid.

Usage: python field_lab_context.py truth80.npz
The interior always comes from survey.js and the matcher never sees the margin.
"""
from pathlib import Path
import base64
import sys
import numpy as np
from scipy.ndimage import gaussian_filter
from field_lab_survey import display_pixels

def make_grid(working_grid):
    with np.load(working_grid, allow_pickle=False) as source:
        ix,iy = 1599,1344
        box = np.s_[iy-154:iy+155,ix-154:ix+155]
        if not source['mask'][box].all():
            raise ValueError("Incomplete context for the survey area")
        raw = source['map80'][box].astype(np.float64)
    grid = gaussian_filter(raw,1,truncate=4)[4:-4:2,4:-4:2][::-1]
    inside = np.s_[25:-25,25:-25]
    levels = np.rint((grid - np.median(grid[inside])) / 4)
    np.testing.assert_array_equal(levels[inside]+112,display_pixels(working_grid))
    outside = np.ones_like(levels,bool)
    outside[inside]=False
    return levels[outside].astype('<i2')

if __name__ == '__main__':
    samples = base64.b64encode(make_grid(Path(sys.argv[1])).tobytes()).decode('ascii')
    lines = ' +\n    '.join(repr(samples[i:i+100]) for i in range(0,len(samples),100))
    path = Path(__file__).resolve().parents[2]/'docs/field-lab/context.js'
    path.write_text("""// Block 8 visual margin. 200 m north-up grid, same reference as survey.js.
(() => {
  const bytes=atob(
    """ + lines + """
  );
  const grid=new Float32Array(151*151);
  for(let i=0,k=0;i<grid.length;i++){
    const x=i%151-25,y=Math.floor(i/151)-25;
    if(x>=0&&x<=100&&y>=0&&y<=100)grid[i]=RFMatch.map.values[y*101+x];
    else grid[i]=4*((bytes.charCodeAt(k++) | bytes.charCodeAt(k++)<<8)<<16>>16);
  }
  globalThis.RFMargin=grid;
})();
""",encoding='utf8')
