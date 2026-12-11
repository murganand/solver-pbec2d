from scipy import *
from matplotlib import *
from matplotlib.pyplot import *
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import MultipleLocator,FormatStrFormatter
from matplotlib.font_manager import FontProperties
import matplotlib.gridspec as gridspec
from numpy import *

rc('text', usetex=True)
rc('font',family='serif',size='25')

infixes = ["000", "001"]

file_suffix = ".txt"
dens_prefix = "dyn/re2d-dyn-"
phas_prefix = "re2d-phase-"

max_den = zeros(3)
max_pha = zeros(3)
min_den = zeros(3)
min_pha = zeros(3)

densities, phases = [], []
for i, infix in enumerate(infixes):
  file = dens_prefix + infix + file_suffix
  print(file)
  data = loadtxt(file)
  densities.append(data)
  max_den[i] = data.max()
  min_den[i] = data.min()
  #file = phas_prefix + infix + file_suffix
  #data = loadtxt(file)
  #phases.append(data)
  #max_pha[i] = data.max()
  #min_pha[i] = data.min()

dx = dy = 0.05
n, nx, ny = shape(densities)

ds = 2.5

xmin = -dx * (nx - 1) / 2
xmax =  dx * (nx - 1) / 2

ymin = -dy * (ny - 1) / 2
ymax =  dy * (ny - 1) / 2

xyrange = [xmin, xmax, ymax, ymin]
myrange = [xmin + ds, xmax - ds, ymin + ds, ymax - ds]

print(n, nx, ny)

xtic = range(-12, 10, 12)
ytic = range(-12, 10, 10)

times = ['$t = 4\\pi$', '$t = 8\\pi$', '$t = 12\\pi$']

###################################################
fig = figure(1, figsize=(9, 12))
subplots_adjust(left=0.045, right=0.99, top=0.93, bottom=0.13, wspace=0.095, hspace=0.095)
gs = gridspec.GridSpec(4, 1)
###################################################
gs0 = gridspec.GridSpecFromSubplotSpec(1, 3, width_ratios=[1.,1.,1.2], subplot_spec=gs[0])
#gs1 = gridspec.GridSpecFromSubplotSpec(1, 3, width_ratios=[1.,1.,1.2], subplot_spec=gs[1])
#gs2 = gridspec.GridSpecFromSubplotSpec(1, 3, width_ratios=[1.,1.,1.2], subplot_spec=gs[2])
#gs3 = gridspec.GridSpecFromSubplotSpec(1, 3, width_ratios=[1.,1.,1.2], subplot_spec=gs[3])
###################################################
label =['(a)', '(b)', '(c)']
for i, z in enumerate(densities):
  ax = fig.add_subplot(gs0[i])
  imshow(z.T, cmap='hot', extent=xyrange, vmax=max_den.max(), vmin = 0, aspect='auto')
  axis(myrange)
  xticks(xtic, [])
  if i == 0:
      yticks(ytic)
      ylabel("$y$")
  else:
      yticks(ytic, [])
  ax.annotate(label[i], xy=(1.05, 1.025), xycoords='axes fraction', fontsize='x-large', xytext=(-15, -15), textcoords='offset points', color='k', horizontalalignment='right', verticalalignment='top')
  if i < 2:
    ax.annotate(times[i], xy=(0.50, 1.025), xycoords='axes fraction', fontsize='medium', xytext=(-15, -15), textcoords='offset points', color='k', horizontalalignment='right', verticalalignment='top')
  else:
    ax.annotate(times[i], xy=(0.60, 1.025), xycoords='axes fraction', fontsize='medium', xytext=(-15, -15), textcoords='offset points', color='k', horizontalalignment='right', verticalalignment='top')
    colorbar()
###################################################
#label =['(d)', '(e)', '(f)']
#for i, z in enumerate(phases):
#   ax = fig.add_subplot(gs1[i])
#   imshow(z.T, cmap='coolwarm', extent=xyrange, vmax=pi, vmin = -pi, aspect='auto')
#   axis(myrange)
#   xticks(xtic, [])
#   xlabel("$x$")
#   if i == 0:
#       ylabel("$y$")
#       yticks(ytic)
#   else:
#       yticks(ytic, [])
#   ax.annotate(label[i], xy=(1.05, 1.025), xycoords='axes fraction', fontsize='x-large', xytext=(-15, -15), textcoords='offset points', color='k', horizontalalignment='right', verticalalignment='top')
#   if i == 2:
#     cbar = colorbar(ticks=[-pi,0,pi])
# #     cbar.ax.set_yticklabels(['$-\\pi$', '$0$', '$\\pi$'])
# ###################################################
# file_suffix = ".txt"
# dens_prefix = "fig02df/dyn/re2d-den-"
# phas_prefix = "fig02df/phase/re2d-phase-"
# densities, phases = [], []
# for i, infix in enumerate(infixes):
#   file = dens_prefix + infix + file_suffix
#   print(file)
#   data = loadtxt(file)
#   densities.append(data)
#   max_den[i] = data.max()
#   min_den[i] = data.min()
#   
#   file = phas_prefix + infix + file_suffix
#   data = loadtxt(file)
#   phases.append(data)
#   max_pha[i] = data.max()
#   min_pha[i] = data.min()
# ###################################################
# label =['(g)', '(h)', '(i)']
# for i, z in enumerate(densities):
#   ax = fig.add_subplot(gs2[i])
#   imshow(z.T, cmap='coolwarm', extent=xyrange, vmax=max_den.max(), vmin = 0, aspect='auto')
#   axis(myrange)
#   xticks(xtic, [])
#   if i == 0:
#       yticks(ytic)
#       ylabel("$y$")
#   else:
#       yticks(ytic, [])
#   ax.annotate(label[i], xy=(1.05, 1.025), xycoords='axes fraction', fontsize='x-large', xytext=(-15, -15), textcoords='offset points', color='k', horizontalalignment='right', verticalalignment='top')
#   if i < 2:
#     ax.annotate(times[i], xy=(0.50, 1.025), xycoords='axes fraction', fontsize='medium', xytext=(-15, -15), textcoords='offset points', color='k', horizontalalignment='right', verticalalignment='top')
#   else:
#     ax.annotate(times[i], xy=(0.60, 1.025), xycoords='axes fraction', fontsize='medium', xytext=(-15, -15), textcoords='offset points', color='k', horizontalalignment='right', verticalalignment='top')
#     colorbar()
# ###################################################
# label =['(j)', '(k)', '(l)']
# for i, z in enumerate(phases):
#   ax = fig.add_subplot(gs3[i])
#   imshow(z.T, cmap='coolwarm', extent=xyrange, vmax=pi, vmin = -pi, aspect='auto')
#   axis(myrange)
#   xticks(xtic)
#   xlabel("$x$")
#   if i == 0:
#       ylabel("$y$")
#       yticks(ytic)
#   else:
#       yticks(ytic, [])
#   ax.annotate(label[i], xy=(1.05, 1.025), xycoords='axes fraction', fontsize='x-large', xytext=(-15, -15), textcoords='offset points', color='k', horizontalalignment='right', verticalalignment='top')
#   if i == 2:
#     cbar = colorbar(ticks=[-pi,0,pi])
#     cbar.ax.set_yticklabels(['$-\\pi$', '$0$', '$\\pi$'])
###################################################

savefig('dyn-2d.pdf', bbox_inches='tight')

