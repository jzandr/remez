import numpy as np
import matplotlib.pyplot as plt
#from matplotlib.colors import FuncNorm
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

residual_min = table[:, 0]
residual_max = table[:, 1]
radius = table[:, 2]
rho = table[:, 3]
inner_iter = table[:, 4]
nodes_updated = table[:, 5]
log_cost_func = table[:, 6]
cond_R = table[:, 7]
cond_D = table[:, 8]

print(nodes_updated)

residual = 0.5 * (residual_min[-1] + residual_max[-1])
#def forward(x):
#    #return residual * np.arcsinh((x - residual) / residual) + residual
#    return residual * np.arcsinh(x / residual)
#def reverse(x):
#    #return residual * np.sinh((x - residual) / residual) + residual
#    return residual * np.sinh(x / residual)
#norm = FuncNorm((forward, reverse))

gm_cond_R = np.exp(np.mean(np.log([c for c in cond_R if c > 0])))
print("gm:", gm_cond_R)

def forward_half(x):
    high = x
    mid = -np.log(np.log1p(np.exp(-x)))
    low = -np.log(-x)
    # low < -33 < mid < 18 < high
    return np.where(x > 18, high, np.where(x < -33, low, mid))
def inverse_half(x):
    high = x
    mid = -np.log(np.expm1(np.exp(-x)))
    low = -np.exp(-x)
    # low < -4 < mid < 18 < high
    return np.where(x > 18, high, np.where(x < -4, low, mid))

#a = np.linspace(-2, 2, 511)
##plt.plot(a, forward_half(a))
#plt.plot(a, inverse_half(a))
#plt.show()
#0/0

figsize = (22/2.54, 22/2.54)

fig, ((ax0, ax1), (ax2, ax3),
      (ax4, ax5), (ax6, ax7)) = plt.subplots(4, 2, figsize=figsize) #, dpi=100)
fig.tight_layout()

pdfname = filename[:-4] + ".pdf"
print(pdfname)

svgname = filename[:-4] + ".svg"
print(svgname)

if True:
#with PdfPages(pdfname) as pdf:
    if False:
        #ax0.plot(np.zeros_like(residual_min), color="k")
        ax0.plot(residual_max, color="C0", label="residual_max")
        ax0.plot(residual_min, color="C1", label="residual_min")
        ax0.grid()
        ax0.legend()

    if True:
        #ax1.plot(np.zeros_like(residual_min), color="k")
        #ax1.plot(forward(residual_min), color="C0", label="residual_min")
        #ax1.plot(forward(residual_max), color="C1", label="residual_max")
        ax0.set_yscale('asinh', linear_width=np.abs(residual))
        ax0.plot(residual_max, color="C0", label="residual_max")
        ax0.plot(residual_min, color="C1", label="residual_min")
        ax0.grid()
        ax0.legend()

    if True:
        cost_func = np.exp(log_cost_func)
        cost_func[cost_func < 1e-300] = 0
        #print(cost_func)
        ax1.semilogy(cost_func, color="C2", label="cost function")
        #print(ax3.get_transform())
        ax1.grid()
        ax1.legend()

    if True:
        ax2.plot(inner_iter, color="C3", label="inner_iter")
        ax2.grid()
        ax2.legend()

    if True:
        ax3.plot(nodes_updated, color="C4", label="nodes_updated")
        ax3.grid()
        ax3.legend()

    if True:
        # matplotlib is stupid
        radius[radius < 1e-300] = 0
        #print(radius)
        ax4.semilogy(radius, color="C5", label="radius")
        ax4.grid()
        ax4.legend()

    if True:
        ax5.axhline(0.125, color="k", linestyle="--")
        ax5.axhline(0.875, color="k", linestyle="--")
        ax5.plot(rho, color="C6", label="rho")
        ax5.set_yscale("function", functions=(forward_half, inverse_half))
        ax5.set_ylim((-3, 2))
        ax5.grid()
        ax5.legend()

    if True:
        ax6.plot(cond_R, color="C7", label="$cond_2(R) - 1$")
        #ax6.set_yscale("function", functions=(np.log1p, np.expm1))
        ax6.set_yscale("asinh", linear_width=gm_cond_R)
        ax6.grid()
        ax6.legend()

    if True:
        ax7.semilogy(cond_D, color="C8", label="$cond_2(D) - 1$")
        ax7.grid()
        ax7.legend()

    plt.savefig(svgname)
    #pdf.savefig(fig)
    #plt.show()
