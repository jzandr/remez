import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import sys

np.seterr(all='ignore')

if len(sys.argv) < 2:
    print("Provide .npy filename")
    sys.exit(1)
filename = sys.argv[1]
table = np.load(filename)
#print(table)
print(table.shape)

x = table[:, 0]
rel_err = table[:, 1]
rel_err_dx = table[:, 2]
rel_err_dx_dx = table[:, 3]


figsize = (22/2.54, 12/2.54)
fig, ax = plt.subplots(1, 1, figsize=figsize) #, dpi=100)
fig.tight_layout()

svgname = filename[:-4] + ".svg"
print(svgname)

ax.plot(x, rel_err)
ax.grid()
#plt.show()
plt.savefig(svgname)
