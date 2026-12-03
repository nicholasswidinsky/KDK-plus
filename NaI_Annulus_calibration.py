import numpy as np
import matplotlib.pyplot as plt
import matplotlib
from pathlib import Path
import statistics
import math
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import time 
import xml.etree.ElementTree as ET
from matplotlib.gridspec import GridSpec
from iminuit import Minuit
from iminuit.cost import ExtendedUnbinnedNLL, ExtendedBinnedNLL
from numba_stats import truncnorm, truncexpon
from scipy.stats import skewnorm
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d
import random

startTime = time.time()

matplotlib.rcParams["font.size"] = 20
matplotlib.rcParams["lines.linewidth"] = 3
matplotlib.rcParams["mathtext.default"] = 'regular'
matplotlib.rcParams['lines.markersize'] = 3


class chData:
    def __init__(self,ch,source,t,E):
        self.t = t
        self.E = E
        self.ch = ch
        self.source = source
        
        self.Ehist = 0
        self.EhistBins = 0
        
        self.n_gauss = 0 #Initial parameters for curve fitting. These are set to 0 primarily because I needed to initialize the parameters
        self.n_exp = 0
        self.tau = 0 
        self.sigma = 0
        self.Mu_gauss = 0
        self.Mu_exp = 0
        self.skew = 0
        
        self.mean = 0 #Mean value of the gaussian fit. 
        self.scale = 0 #Energy scale factor. 
        
    def scaleEnergy(self,scale):
        scaledE = []
        for e in self.E:
            scaledE.append(e/scale)
            
        scaledBins = []
        for i in self.EhistBins:
                scaledBins.append(i/scale)
                
        self.E = scaledE
        self.EhistBins = scaledBins
        
    def Plot1DEnergyHist(self,ax,bins,binRange,norm = False,log = False,plotVar = False):
        self.Ehist, self.EhistBins = BinHistograms(self.E,binRange,bins)
        
        if plotVar:
            plots = ax.hist(self.EhistBins[:-1],bins = self.EhistBins,weights = self.Ehist/(self.t[-1]-self.t[0]),density = norm, histtype = 'step', label = self.source, log = log, linewidth = 3)
            return plots
        else:
            ax.hist(self.EhistBins[:-1],bins = self.EhistBins,weights = self.Ehist/(self.t[-1]-self.t[0]),density = norm, histtype = 'step', label = self.source, log = log, linewidth = 3)
            
    def expSkewGaussFit(self, ax, xLim,nBins):
        #########################################################################
        #   Function that will fit the data that has been provided, as well as  #
        #   plotting the data for the histogram that was fit.                   #
        #########################################################################
        #   Variables:                                                          #
        #       - data: unbinned histogram data.                                #
        #       - ax: matplotlib axis that I will plot the histogram on.        #
        #       - xLim: The range over which this data will be plotted.         #
        #########################################################################
        binWidth = 5
        bins, step = np.linspace(xLim[0], xLim[1], nBins+1, retstep=True)
        counts, mplbins, patches = ax.hist(self.E, bins = bins, density = False, log = False, histtype = 'step', lw = 3, label = 'Data')
        # plt.show()
        maxInd = np.where(counts == max(counts[30:])) #Determine the index of the largest bin in the histogram. 
        c = ExtendedBinnedNLL(counts,bins, exp_gauss_skew_CDF)
        #c = ExtendedBinnedNLL(truncHist,truncbins, exp_gauss_skew_CDF)
        #0: n_gauss
        #1: n_exp
        #2: tau
        #3: Sigma
        #4: Mu_gauss
        #5: mu_exp
        #6: skew
        self.n_gauss = sum(counts)
        self.nexp = 0.2*self.n_gauss
        self.tau = 10
        self.Mu_gauss = (xLim[1]+xLim[0])/2 #counts[maxInd[0]]
        self.Mu_exp = xLim[0]
        self.sigma = 0.1*self.Mu_gauss
        
        initFit = [self.n_gauss,self.n_exp,self.tau,self.sigma,self.Mu_gauss,self.Mu_exp,self.skew] #NaI raw fit params
        
        # initFit = [9e3,100,50,200,1800,200,1]
        
        m = Minuit(c ,n_gauss = initFit[0], n_exp = initFit[1],tau = initFit[2], sigma = initFit[3], mu_gauss = initFit[4], mu_exp = initFit[5], skew = initFit[6],xLim1 = xLim[0],xLim2 = xLim[1])
        m.limits["n_gauss", "n_exp", "tau", "sigma", "mu_gauss", "mu_exp"] = (0, None)
        m.limits['skew'] = (None,None)
        m.fixed["xLim1","xLim2"] = True
        # print(m)
        #m.simplex() #Another fitting procedure. Less accurate but faster. Seems to make my chi^2 go from 0.8 - 1.3
        m.migrad()
        m.hesse()    
        print(r'$chi$^2 / ndof = ' + f"{m.fval/m.ndof}")
        print(m)
        # print(m.values[4])
        # print(f'chi^2 = {m.fval}') #prints the chi_^2
        # print(f'ndof = {m.ndof}') #prints the number of degrees of freedom 
        
        self.mean = m.values[4] + m.values[3] * (m.values[6]/(1+np.sqrt(m.values[6]**2)))*np.sqrt(2/np.pi)
        
        xRange = np.linspace(xLim[0], xLim[1], 1000)
        expGauss = step * exp_gauss_skew(xRange, m.values[0],m.values[1],m.values[2],m.values[3],m.values[4],m.values[5],m.values[6], xLim[0], xLim[1])[1]
        exp = step * expFunc(xRange,m.values[1],m.values[5],m.values[2], xLim[0], xLim[1])[1]
        gauss = step * gauss_skew(xRange,m.values[0], m.values[3],m.values[4],m.values[6])
        
        initexpGauss = step * exp_gauss_skew(xRange, initFit[0],initFit[1],initFit[2],initFit[3],initFit[4],initFit[5],initFit[6], xLim[0], xLim[1])[1]
        initexp = step * expFunc(xRange,initFit[1],initFit[5],initFit[2], xLim[0], xLim[1])[1]
        initgauss = step * gauss_skew(xRange,initFit[0], initFit[3],initFit[4],initFit[6])
        
        ax.plot(xRange,expGauss, label = 'fit', linewidth = 4)
        ax.plot(xRange,exp, linestyle = "dashed", color = 'black', alpha = 0.5)
        ax.plot(xRange,gauss, linestyle = "dashed", color = 'black', alpha = 0.5)
        ax.axvline(self.mean,color = 'red', label = f'Mean = {round(self.mean,2)}')
        ax.plot([],[],' ', label = r"$\chi$^2/dof = " + f"{round(m.fval/m.ndof,2)}")
        # ax.plot([],[],' ',label = f"Fit ndof = {m.ndof}")
        
        
        return m,expGauss,xRange
        
 
def exp_gauss_skew(x,n_gauss,n_exp,tau,sigma,mu_gauss,mu_exp,skew, xLim1,xLim2):
    
    # skew = n_gauss*skewnorm.pdf(x,a = skew, loc = mu_gauss, scale = sigma)
    # expon = n_exp * truncexpon.pdf(x, xLim1, xLim2, loc = mu_exp, scale = tau)
    
    return n_gauss+n_exp, (n_gauss*skewnorm.pdf(x,a = skew, loc = mu_gauss, scale = sigma) + n_exp * truncexpon.pdf(x, xLim1, xLim2, loc = mu_exp, scale = tau))

def exp_gauss_skew_CDF(x,n_gauss,n_exp,tau,sigma,mu_gauss,mu_exp,skew, xLim1,xLim2):
    return (n_gauss*skewnorm.cdf(x,a = skew, loc = mu_gauss, scale = sigma) + n_exp * truncexpon.cdf(x, xLim1, xLim2, loc = mu_exp, scale = tau))

def expFunc(x, n_exp, mu_exp, tau, xLim1,xLim2):
    return n_exp, n_exp * truncexpon.pdf(x, xLim1, xLim2, loc = mu_exp, scale = tau)

def gauss_skew(x,n_gauss,sigma,mu_gauss,skew):
    return n_gauss*skewnorm.pdf(x,a = skew, loc = mu_gauss, scale = sigma) 
        
def BinHistograms(data, Range, numBins):
    #########################################
    #   Small function to bin histograms    #
    #########################################
    
    binRange = np.linspace(Range[0],Range[1],numBins) #Sets the range to bin over. 
    hist,binedges = np.histogram(data,binRange) #Bins the histogram. 
    
    return hist, binedges   
       
def ReadInData(filepath,ch,source):
    timeData,energy = [],[]
    with open(filepath) as f:
        next(f)
        for line in f:
            data = line.split('\n')[0].split(';')
            
            timeData.append(int(data[1])/1E12)
            energy.append(int(data[2]))
            
    combinedData = chData(ch,source,timeData,energy)
            
    return combinedData
            
def ReadInFilePaths(init):
    # bck,Cs,Zn,Co60,Na = [],[],[],[],[]
    # CsWindow,ZnWindow,CoWindow,NaWindow = [],[],[],[],[]
    
    with open(init) as f:
        lines = f.readlines()
        # print(lines)
        saveFP = lines[0].split("\n")[0].split("\t")[1]
        bck = [Path(lines[1].split('\n')[0].split('\t')[1]),lines[1].split('\n')[0].split('\t')[2]]
        Cs = [Path(lines[2].split('\n')[0].split('\t')[1]),lines[2].split('\n')[0].split('\t')[2]]
        Zn = [Path(lines[3].split('\n')[0].split('\t')[1]),lines[3].split('\n')[0].split('\t')[2]]
        Co = [Path(lines[4].split('\n')[0].split('\t')[1]),lines[4].split('\n')[0].split('\t')[2]]
        Na = [Path(lines[5].split('\n')[0].split('\t')[1]),lines[5].split('\n')[0].split('\t')[2]]
        

        CsWindow = [[int(lines[6].split('\n')[0].split('\t')[1].split(',')[0]),int(lines[6].split('\n')[0].split('\t')[1].split(',')[1])],
                    [int(lines[6].split('\n')[0].split('\t')[2].split(',')[0]),int(lines[6].split('\n')[0].split('\t')[2].split(',')[1])],
                    [int(lines[6].split('\n')[0].split('\t')[3].split(',')[0]),int(lines[6].split('\n')[0].split('\t')[3].split(',')[1])],
                    [int(lines[6].split('\n')[0].split('\t')[4].split(',')[0]),int(lines[6].split('\n')[0].split('\t')[4].split(',')[1])]]
        
        ZnWindow = [[int(lines[7].split('\n')[0].split('\t')[1].split(',')[0]),int(lines[7].split('\n')[0].split('\t')[1].split(',')[1])],
                    [int(lines[7].split('\n')[0].split('\t')[2].split(',')[0]),int(lines[7].split('\n')[0].split('\t')[2].split(',')[1])],
                    [int(lines[7].split('\n')[0].split('\t')[3].split(',')[0]),int(lines[7].split('\n')[0].split('\t')[3].split(',')[1])],
                    [int(lines[7].split('\n')[0].split('\t')[4].split(',')[0]),int(lines[7].split('\n')[0].split('\t')[4].split(',')[1])]]
        
        CoWindow = [[int(lines[8].split('\n')[0].split('\t')[1].split(',')[0]),int(lines[8].split('\n')[0].split('\t')[1].split(',')[1])],
                    [int(lines[8].split('\n')[0].split('\t')[2].split(',')[0]),int(lines[8].split('\n')[0].split('\t')[2].split(',')[1])],
                    [int(lines[8].split('\n')[0].split('\t')[3].split(',')[0]),int(lines[8].split('\n')[0].split('\t')[3].split(',')[1])],
                    [int(lines[8].split('\n')[0].split('\t')[4].split(',')[0]),int(lines[8].split('\n')[0].split('\t')[4].split(',')[1])]]
        
        NaWindow = [[[int(lines[9].split('\n')[0].split('\t')[1].split(',')[0]),int(lines[9].split('\n')[0].split('\t')[1].split(',')[1])],
                     [int(lines[9].split('\n')[0].split('\t')[1].split(',')[2]),int(lines[9].split('\n')[0].split('\t')[1].split(',')[3])],
                     [int(lines[9].split('\n')[0].split('\t')[1].split(',')[4]),int(lines[9].split('\n')[0].split('\t')[1].split(',')[5])]],
                    [[int(lines[9].split('\n')[0].split('\t')[2].split(',')[0]),int(lines[9].split('\n')[0].split('\t')[2].split(',')[1])],
                     [int(lines[9].split('\n')[0].split('\t')[2].split(',')[2]),int(lines[9].split('\n')[0].split('\t')[2].split(',')[3])],
                     [int(lines[9].split('\n')[0].split('\t')[2].split(',')[4]),int(lines[9].split('\n')[0].split('\t')[2].split(',')[5])]],
                    [[int(lines[9].split('\n')[0].split('\t')[3].split(',')[0]),int(lines[9].split('\n')[0].split('\t')[3].split(',')[1])],
                     [int(lines[9].split('\n')[0].split('\t')[3].split(',')[2]),int(lines[9].split('\n')[0].split('\t')[3].split(',')[3])],
                     [int(lines[9].split('\n')[0].split('\t')[3].split(',')[4]),int(lines[9].split('\n')[0].split('\t')[3].split(',')[5])]],
                    [[int(lines[9].split('\n')[0].split('\t')[4].split(',')[0]),int(lines[9].split('\n')[0].split('\t')[4].split(',')[1])],
                     [int(lines[9].split('\n')[0].split('\t')[4].split(',')[2]),int(lines[9].split('\n')[0].split('\t')[4].split(',')[3])],
                     [int(lines[9].split('\n')[0].split('\t')[4].split(',')[4]),int(lines[9].split('\n')[0].split('\t')[4].split(',')[5])]]
                    ]
        
    return saveFP,bck,Cs,Zn,Co,Na,CsWindow,ZnWindow,CoWindow,NaWindow
        

  
  
initFile = '/home/nick/PhD/KDK+/Annulus_Compton_scatter_V1/NaI_Annulus_calibration/CFD_lower_HV_Outside_front_Source.txt'

saveFP,bck,Cs,Zn,Co,Na,CsWindows,ZnWindows,CoWindows,NaWindows = ReadInFilePaths(initFile)        



Channels = [8,10,12,14]
bckData,CsData,ZnData,Co57Data,Co60Data,NaData = [],[],[],[],[],[]

for ch in Channels:
    bckData.append(ReadInData(filepath = bck[0] / f'{bck[1]}_Ch_{ch}.CSV',ch = ch,source = 'Background'))
    CsData.append(ReadInData(filepath = Cs[0] / f'{Cs[1]}_Ch_{ch}.CSV',ch = ch,source = 'Cs-137'))
    ZnData.append(ReadInData(filepath = Zn[0] / f'{Zn[1]}_Ch_{ch}.CSV',ch = ch,source = 'Zn-65'))
    # Co57Data.append(ReadInData(filepath = Co57FP / f'{Co57FN}_Ch_{ch}.CSV',ch = ch,source = 'Co-57'))
    Co60Data.append(ReadInData(filepath = Co[0] / f'{Co[1]}_Ch_{ch}.CSV',ch = ch,source = 'Co-60'))
    NaData.append(ReadInData(filepath = Na[0] / f'{Na[1]}_Ch_{ch}.CSV',ch = ch,source = 'Na-22'))
    
readInTime = time.time()
print(f'Read in time: {readInTime - startTime}')


BinRange = [0,4000]
Bins = 100
log = True
norm = False

fig,ax = plt.subplots(2,2, figsize = (20,20))
plt.tight_layout()
plt.subplots_adjust(left = 0.1, bottom = 0.1,hspace=0.2,wspace = 0.2,top = 0.95)



bck = bckData[0].Plot1DEnergyHist(ax[0,0],bins= Bins,binRange = BinRange,norm = norm,log = log,plotVar = True)
Cs = CsData[0].Plot1DEnergyHist(ax[0,0],bins= Bins,binRange = BinRange,norm = norm,log = log,plotVar = True)
Zn = ZnData[0].Plot1DEnergyHist(ax[0,0],bins= Bins,binRange = BinRange,norm = norm,log = log,plotVar = True)
# Co57 = Co57Data[0].Plot1DEnergyHist(ax[0,0],bins= Bins,binRange = BinRange,norm = norm,log = log,plotVar = True)
Co60 = Co60Data[0].Plot1DEnergyHist(ax[0,0],bins= Bins,binRange = BinRange,norm = norm,log = log,plotVar = True)
Na = NaData[0].Plot1DEnergyHist(ax[0,0],bins= Bins,binRange = BinRange,norm = norm,log = log,plotVar = True)

# ax[0,0].legend(loc = 'best')
ax[0,0].set_xlabel('Integral ADC Channel')
ax[0,0].set_ylabel('Counts/bin/s')


bckData[1].Plot1DEnergyHist(ax[0,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
CsData[1].Plot1DEnergyHist(ax[0,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
ZnData[1].Plot1DEnergyHist(ax[0,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
# Co57Data[1].Plot1DEnergyHist(ax[0,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
Co60Data[1].Plot1DEnergyHist(ax[0,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
NaData[1].Plot1DEnergyHist(ax[0,1],bins= Bins,binRange = BinRange,norm = norm,log = log)

# ax[0,1].legend(loc = 'best')
ax[0,1].set_xlabel('Integral ADC Channel')
ax[0,1].set_ylabel('Counts/bin/s')


bckData[2].Plot1DEnergyHist(ax[1,0],bins= Bins,binRange = BinRange,norm = norm,log = log)
CsData[2].Plot1DEnergyHist(ax[1,0],bins= Bins,binRange = BinRange,norm = norm,log = log)
ZnData[2].Plot1DEnergyHist(ax[1,0],bins= Bins,binRange = BinRange,norm = norm,log = log)
# Co57Data[2].Plot1DEnergyHist(ax[1,0],bins= Bins,binRange = BinRange,norm = norm,log = log)
Co60Data[2].Plot1DEnergyHist(ax[1,0],bins= Bins,binRange = BinRange,norm = norm,log = log)
NaData[2].Plot1DEnergyHist(ax[1,0],bins= Bins,binRange = BinRange,norm = norm,log = log)

# ax[1,0].legend(loc = 'best')
ax[1,0].set_xlabel('Integral ADC Channel')
ax[1,0].set_ylabel('Counts/bin/s')



bckData[3].Plot1DEnergyHist(ax[1,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
CsData[3].Plot1DEnergyHist(ax[1,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
ZnData[3].Plot1DEnergyHist(ax[1,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
# Co57Data[3].Plot1DEnergyHist(ax[1,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
Co60Data[3].Plot1DEnergyHist(ax[1,1],bins= Bins,binRange = BinRange,norm = norm,log = log)
NaData[3].Plot1DEnergyHist(ax[1,1],bins= Bins,binRange = BinRange,norm = norm,log = log)

# ax[1,1].legend(loc = 'best')
ax[1,1].set_xlabel('Integral ADC Channel')
ax[1,1].set_ylabel('Counts/bin/s')


ax[0,0].set_title('NaI 1')
ax[0,1].set_title('NaI 2')
ax[1,0].set_title('NaI 3')
ax[1,1].set_title('NaI 4')

ax = ax.flatten() # Flatten to iterate easily
handles, labels = ax[0].get_legend_handles_labels()

# Place legend at the bottom (loc='lower center') 
# bbox_to_anchor moves it relative to the figure
fig.legend(handles, labels, loc='lower center', ncol=4, bbox_to_anchor=(0.5, 0.0))

# ax[0,0].legend(handles = [bck,Cs,Zn,Co57,Co60,Na] , labels=['Background', 'Cs-137', 'Zn-65','Co-57','Co-60','Na-22'],loc='upper center', 
            #  bbox_to_anchor=(0.5, -0.2),fancybox=False, shadow=False, ncol=3)
# plt.show()

plt.savefig(f'{saveFP}/All_sources_hist.png')    


# CsWindows = [[275,475],[430,700],[415,665],[275,475]]


bins = [100,65,50,100]

#Cs Fitting 
fig,ax = plt.subplots(2,4, figsize = (40,20))
plt.tight_layout()
for i,dat in enumerate(CsData):
    dat.Plot1DEnergyHist(ax[0,i],bins = 100, binRange = BinRange, norm = norm, log = True)
    m,expGauss,xRange = dat.expSkewGaussFit(ax = ax[1,i], xLim = CsWindows[i],nBins = bins[i])
    
    # ax[0,i].plot(xRange,expGauss, label = 'fit', linewidth = 4)
    
    ax[0,i].set_title(f'Na {i+1}')
    ax[0,i].set_xlabel('ADC Channels')
    ax[0,i].set_ylabel('Counts/bin/s')
    
    ax[1,i].set_xlabel('ADC Channels')
    ax[1,i].set_ylabel('Counts/bin')
    
    ax[0,i].legend(loc = 'best')
    ax[1,i].legend(loc = 'best')
    
CsSaveFP = Path(saveFP) / "CsFits"
Path(CsSaveFP).mkdir(parents = True, exist_ok = True)
plt.savefig(f'{CsSaveFP}/CsFits_all_channels.png')
# plt.show()


# ZnWindows = [[500,750],[775,1090],[720,1000],[500,725]]
bins = [50,40,40,40]
#Zn Fitting 
fig,ax = plt.subplots(2,4, figsize = (40,20))
plt.tight_layout()
for i,dat in enumerate(ZnData):
    dat.Plot1DEnergyHist(ax[0,i],bins = 100, binRange = BinRange, norm = norm, log = True)
    m,expGauss,xRange = dat.expSkewGaussFit(ax = ax[1,i], xLim = ZnWindows[i],nBins = bins[i])
    
    # ax[0,i].plot(xRange,expGauss, label = 'fit', linewidth = 4)
    
    ax[0,i].set_title(f'Na {i+1}')
    ax[0,i].set_xlabel('ADC Channels')
    ax[0,i].set_ylabel('Counts/bin/s')
    
    ax[1,i].set_xlabel('ADC Channels')
    ax[1,i].set_ylabel('Counts/bin')
    
    ax[0,i].legend(loc = 'best')
    ax[1,i].legend(loc = 'best')

ZnSaveFP = Path(saveFP) / "ZnFits"
Path(ZnSaveFP).mkdir(parents = True, exist_ok = True)
plt.savefig(f'{ZnSaveFP}/ZnFits_all_channels.png')
# plt.show()

bins = [40,40,40,35]
# NaWindows = [[[220,370],[600,820],[900,1100]],[[310,540],[920,1160],[1290,1630]],[[285,540],[840,1090],[1200,1500]],[[175,400],[600,825],[900,1100]]]
#Zn Fitting 
fig,ax = plt.subplots(4,4, figsize = (40,40))
plt.tight_layout()
for i,dat in enumerate(NaData):
    dat.Plot1DEnergyHist(ax[0,i],bins = 100, binRange = BinRange, norm = norm, log = True)
    m,expGauss,xRange = dat.expSkewGaussFit(ax = ax[1,i], xLim = NaWindows[i][0],nBins = bins[i])
    m,expGauss,xRange = dat.expSkewGaussFit(ax = ax[2,i], xLim = NaWindows[i][1],nBins = bins[i])
    m,expGauss,xRange = dat.expSkewGaussFit(ax = ax[3,i], xLim = NaWindows[i][2],nBins = bins[i])
    
    # ax[0,i].plot(xRange,expGauss, label = 'fit', linewidth = 4)
    
    ax[0,i].set_title(f'Na {i+1}')
    ax[0,i].set_xlabel('ADC Channels')
    ax[0,i].set_ylabel('Counts/bin/s')
    
    ax[1,i].set_xlabel('ADC Channels')
    ax[1,i].set_ylabel('Counts/bin')
    
    ax[2,i].set_xlabel('ADC Channels')
    ax[2,i].set_ylabel('Counts/bin')
    
    ax[3,i].set_xlabel('ADC Channels')
    ax[3,i].set_ylabel('Counts/bin')
    
    
    ax[0,i].legend(loc = 'best')
    ax[1,i].legend(loc = 'best')
    ax[2,i].legend(loc = 'best')
    ax[3,i].legend(loc = 'best')

NaSaveFP = Path(saveFP) / "NaFits"
Path(NaSaveFP).mkdir(parents = True, exist_ok = True)
plt.savefig(f'{NaSaveFP}/NaFits_all_channels.png')
    
    
    