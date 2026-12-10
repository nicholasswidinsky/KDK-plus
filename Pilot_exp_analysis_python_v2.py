import ROOT
import numpy as np
from pathlib import Path
import math
import xml.etree.ElementTree as ET

#########################################################################################
# Global Settings
#########################################################################################
# ROOT.gROOT.SetBatch(True)
ROOT.EnableImplicitMT() #Enables implicit multithreading to speed up the code. 

ROOT.gInterpreter.Declare("""
    std::string FlagsToHex(unsigned int flags) {
        char buf[16];
        snprintf(buf, sizeof(buf), "0x%04X", flags);
        return std::string(buf);
    }
    """)
ROOT.gStyle.SetPalette(ROOT.kBlueGreenYellow) #Colour palette for the 2D Histograms

ROOT.gStyle.SetLabelSize(0.05, "XYZ")   # axis tick-label size (numbers along the axis)
ROOT.gStyle.SetTitleSize(0.05, "XYZ")   # axis title size (e.g. "Energy (ADC)")
ROOT.gStyle.SetTitleFontSize(0.06)      # the histogram's own title (top of plot)
ROOT.gStyle.SetTextSize(0.05)           # general text (legends, TLatex, etc., unless overridden)
ROOT.gStyle.SetLegendTextSize(0.1)   
#########################################################################################

#A cycle of colours that are distinct (to non-colour blind people) for use in the flags plot.
distinctColors = [
    ROOT.kBlue, ROOT.kRed, ROOT.kGreen+2, ROOT.kMagenta,
    ROOT.kOrange+1, ROOT.kCyan+1, ROOT.kViolet, ROOT.kSpring+4,
    ROOT.kPink+9, ROOT.kAzure+7, ROOT.kYellow+2, ROOT.kTeal+3,
    ROOT.kGray+2, ROOT.kBlack
]

class coincData:
    def __init__(self,file,channels,chLabels,saveFP, NaICh):
        self.file = file
        self.Rfile = ROOT.TFile.Open(str(self.file))
        
        self.channels = channels
        self.chLabels = chLabels
        
        self.NaICh = NaICh
        
        self.saveFP = saveFP
        
        self.combinedLSC = False
        self.scaledNaI = False
        self.scaledLSC = False
        
        for ch in self.channels:
            if "Left" in self.chLabels[f'Channel {ch}'][0]:
                self.Lch = ch
            elif "Right" in self.chLabels[f'Channel {ch}'][0]:
                self.Rch = ch
        
        
        self.cols = []
        for ch in self.channels:
            ChCol = [f"Timestamp_{ch}",f"Board_{ch}",f"Energy_{ch}",f"EnergyShort_{ch}",f"Flags_{ch}"]
            self.cols += ChCol
            
        self.cPairsStr = '_'.join([str(i) for i in channels])
        self.tree = self.Rfile.Get(f"coinc_ch_{self.cPairsStr}")
        
        self.df = ROOT.RDataFrame(self.tree)
        
    def calcTimeDiff(self):
        #Calculate the time difference for each event in the coincidence pair. The resulting time difference has units of ns. 
        tDiffCols = []
        
        for i,chi in enumerate(self.channels):
            j = i
            while j < len(self.channels):
                colName = f"Time_diff_ch_{chi}_ch_{self.channels[j]}"

                self.df = self.df.Define(colName,f"((Long64_t)Timestamp_{chi} - (Long64_t)Timestamp_{self.channels[j]})/1000")   
                
                tDiffCols.append(colName) 
                j +=1
        
        self.cols += tDiffCols
            
    def calcDays(self):
        #Calculate the timestamps in days from the first event. 
        
        dtCols = []
        for ch in self.channels:
            dtColName = f"Timestamp_{ch}_days"
            startT = self.tree.GetLeaf(f"Timestamp_{ch}").GetValue(0)
            self.df = self.df.Define(dtColName, f"((Long64_t)Timestamp_{ch} - (Long64_t){startT})/1e12/3600/24")
            
            dtCols.append(dtColName)
            
        self.cols += dtCols
        
    def convertFlags(self):
        #Converts the flags into hexadecimal 
        
        flagsHexCols = []
        for ch in self.channels:
            colName = f"Flags_{ch}_hex"
            self.df = self.df.Define(colName, f"FlagsToHex(Flags_{ch})")

            flagsHexCols.append(colName)
            
        self.cols += flagsHexCols

        
    def scaleTokeV(self,NaIScale,LSCScale):
        #Converts the integrals from ADC into keV. 
        
        kevCols = []
        
        self.NaIScale = NaIScale
        self.LSCScale = LSCScale
        
        for ch in self.channels:
            
            colName = f"Energy_{ch}_keV"
            
            if ch == 0 or ch == 1:
                #Skip any energy column that is for the two LSC channels. These will get scale independently
                continue
            else:

                NaIScaleFactor = NaIScale[self.chLabels[f'Channel {ch}'][0]]
                self.df = self.df.Define(colName, f"Energy_{ch} * {NaIScaleFactor}")
                kevCols.append(colName)
                
        self.scaledNaI = True
                
        if self.combinedLSC:
            colName = f"Energy_LSC_keV"
            
            self.df = self.df.Define(colName, f"Energy_LSC / {LSCScale}")
            
            kevCols.append(colName)
            
            self.scaledLSC = True
            
        self.cols += kevCols
            
        
    def combineLSCSignal(self):
        #combines the two LSC PMTs into a single signal. 
        
        colName = f"Energy_LSC"
        
        self.df = self.df.Define(colName, f"std::sqrt(Energy_{self.Lch} * Energy_{self.Rch})")
        
        self.cols.append(colName)
        
        self.combinedLSC = True
        
        
    def cutData(self,TDiff = False,Energy = False,Pileup = False, Saturation = False):
        
        if TDiff:
            self.df = self.df.Filter(f"Time_diff_ch_0_ch_1 < 100 && Time_diff_ch_0_ch_1 > -100")
            for ch in self.NaICh:
                self.df = self.df.Filter(f"Time_diff_ch_0_ch_{ch} < -100 && Time_diff_ch_0_ch_{ch} > -400")
                self.df = self.df.Filter(f"Time_diff_ch_1_ch_{ch} < -100 && Time_diff_ch_1_ch_{ch} > -400")
                
        
        if Energy:
            for ch in self.NaICh:
                self.df = self.df.Filter(f"Energy_{ch}_keV > 461 && Energy_{ch}_keV < 561")
        
        
    def _plotItems(self):
        #List of (label, column, (lo, hi), units) for each quantity to plot.
        items = []
        if self.combinedLSC:
            col = "Energy_LSC_keV" if self.scaledLSC else "Energy_LSC"
            rng = (0, 4000 / self.LSCScale) if self.scaledLSC else (0, 4000)
            items.append(("Combined LSC", col, rng, "keV" if self.scaledLSC else "ADC"))
        for ch in self.channels:
            name = self.chLabels[f'Channel {ch}'][0]
            if "LSC" in name:
                continue  # handled by the combined signal
            if self.scaledNaI:
                col = f"Energy_{ch}_keV"
                rng = (0, 4000 * self.NaIScale[name])
                units = "keV"
            else:
                col, rng, units = f"Energy_{ch}", (0, 4000), "ADC"
            items.append((name, col, rng, units))
        return items
    
    def createHistograms(self,nbins = 100, H1D = True, H2D = True, Tdiff = True):
        
        items = self._plotItems()
        print(items)
        n = len(items)
        
        if H1D:
            self.Hist1D = []
            for label,col,(binL,binU), unit in items:
                hist = self.df.Histo1D(
                    (f"Energy_hist{label.replace(' ','_')}",
                     f"{label};{label} Integral ({unit});Counts",
                     nbins,binL,binU),
                    col)
                hist.SetLineWidth(3)
                self.Hist1D.append(hist)
                
        if H2D:
            self.Hist2D = [[None] *n for _ in range(n)]
            
            for i in range(n):
                for j in range(i,n):
                    Xlabel,Xcol,(XbinL,XbinU),Xunit = items[i]            
                    Ylabel,Ycol,(YbinL,YbinU),Yunit = items[j]   
                    
                    hist = self.df.Histo2D(
                        (f"Energy_hist_{i}_{j}",
                         f"{Xlabel} vs {Ylabel};{Xlabel} integral ({Xunit});{Ylabel} integral ({Yunit})",
                         nbins,XbinL,XbinU,nbins,YbinL,YbinU),
                        Xcol,
                        Ycol)
                    
                    hist.SetStats(0)
                    
                    self.Hist2D[i][j] = hist    
                    
        if Tdiff:
            self.TdiffHist = [[None] *n for _ in range(n)]
            
            for i in range(n):
                for j in range(i,n):
                    chi = self.channels[i]
                    chj = self.channels[j]
                    # Xlabel,Xcol,(XbinL,XbinU),Xunit = items[i]            
                    # Ylabel,Ycol,(YbinL,YbinU),Yunit = items[j]   
                    
                    hist = self.df.Histo1D((f"TDiff_hist_ch_{chi}_{chj}_vs_Energy_{chi}", 
                                                      f"Tdiff {chLabels[f'Channel {chi}'][0]} - {chLabels[f'Channel {chj}'][0]};Time Difference (ns);Counts",
                                                       nbins,-600,600),
                                                     f"Time_diff_ch_{chi}_ch_{chj}")
                    hist.SetStats(0)
                    
                    self.TdiffHist[i][j] =hist
                     
        
    
                
                
    def plot1DEnergyHist(self):
        #Plot the 1D energy histogram. This is one of the main histograms that I will analyze.
        
        if self.combinedLSC:
            numChannels = len(self.channels) -1
        else:
            numChannels = len(self.channels)
        self.Hist1DCanvas = ROOT.TCanvas(f'Hist_1D_canvas_cPair_{self.cPairsStr}',f'Hist 1D Coinc: {self.cPairsStr}',1000 * numChannels,1200)
        
        ncol = math.ceil(np.sqrt(numChannels))
        nrow = math.ceil(numChannels/ncol)
        
        self.Hist1DCanvas.Divide(ncol,nrow)
        
        for i,hist in enumerate(self.Hist1D):
            pad = self.Hist1DCanvas.cd(i+1)
            canvasPadding(pad,0.15,0.1,0.15,0.2)
            
            hist.GetXaxis().SetNdivisions(505)
            
            hist.Draw()
            
            self.Hist1DCanvas.Update()
            
        saveFileName = self.saveFP / f"Coinc_{self.cPairsStr}_figures" / "Integral_dist_1D.png"
        self.Hist1DCanvas.SaveAs(str(saveFileName))
        
        saveFileName = self.saveFP / f"Coinc_{self.cPairsStr}_figures" / "Integral_dist_1D.pdf"
        self.Hist1DCanvas.SaveAs(str(saveFileName))
            
    def plot2DEnergyHist(self):
        #Plot the 2D energy histogram. This is the other main histogram that I will analyze
    
        
        n = len(self.Hist2D)
            
        self.Hist2DCanvas = ROOT.TCanvas(f'Hist_2D_canvas_cPair_{self.cPairsStr}',f'Hist 2D Coinc: {self.cPairsStr}',1000 * n,1200)
        
        
        self.Hist2DCanvas.Divide(n,n)
        
        padInd = 1
        for i in range(n):
            print(len(self.Hist2D[i]))
            for j in range(i,n):
                # if j < i:
                #     padInd +=1
                # else:
                #     pad = self.Hist2DCanvas.cd(padInd)
                pad = self.Hist2DCanvas.cd(i*n+j+1)
                canvasPadding(pad,0.15,0.1,0.15,0.2)
                    
                self.Hist2D[i][j].Draw("colz")
                    
        self.Hist2DCanvas.Update()
        
        saveFileName = self.saveFP / f"Coinc_{self.cPairsStr}_figures" /  "Integral_dist_2D.png"
        self.Hist2DCanvas.SaveAs(str(saveFileName))
        
        saveFileName = self.saveFP / f"Coinc_{self.cPairsStr}_figures" / "Integral_dist_2D.pdf"
        self.Hist2DCanvas.SaveAs(str(saveFileName))
        
        
    def plotTimeDiffHist(self):
        #Plot the 2D energy histogram. This is the other main histogram that I will analyze
    
        
        n = len(self.TdiffHist)
            
        self.TdiffHistCanvas = ROOT.TCanvas(f'Tdiff_hist_canvas_cPair_{self.cPairsStr}',f'Tdiff Hist Coinc: {self.cPairsStr}',1000 * n,1200)
        
        
        self.TdiffHistCanvas.Divide(n,n)
        
        padInd = 1
        for i in range(n):
            print(len(self.TdiffHist[i]))
            for j in range(i,n):
                # if j < i:
                #     padInd +=1
                # else:
                #     pad = self.Hist2DCanvas.cd(padInd)
                pad = self.TdiffHistCanvas.cd(i*n+j+1)
                canvasPadding(pad,0.15,0.1,0.15,0.2)
                    
                self.TdiffHist[i][j].Draw("colz")
                    
        self.TdiffHistCanvas.Update()
        
        saveFileName = self.saveFP / f"Coinc_{self.cPairsStr}_figures" /  "Tdiff_hist.png"
        self.TdiffHistCanvas.SaveAs(str(saveFileName))
        
        saveFileName = self.saveFP / f"Coinc_{self.cPairsStr}_figures" /  "Tdiff_hist.pdf"
        self.TdiffHistCanvas.SaveAs(str(saveFileName))
        
        
            

        
        
def canvasPadding(pad,L,R,T,B):
    pad.SetLeftMargin(L)
    pad.SetRightMargin(R)   
    pad.SetTopMargin(T)
    pad.SetBottomMargin(B)     
        
    
    
def ReadInChannelNames(settings):
    ##############################################################################################
    #   Function that reads in the settings.xml file produced by CoMPASS to grab the channel     #
    #   labels and make a dictionary for them. Note that I did use chatGPT to make this function #
    #   As much as it shames me, I had no idea how to read in this file so I cheated a bit.      #
    #   I have gone through the code, and the comments that ChatGPT left and it all makes sense. #
    #   I have also tested it to ensure that it is working properly.                             #
    ##############################################################################################    

    # Parse the XML file into a tree structure
    tree = ET.parse(settings)
    root = tree.getroot()

    # Initialize an empty dictionary to store channel index and label pairs
    channels = {}

    # Iterate over every <channel> element in the file
    for ch in root.iter("channel"):
        # Find the <index> tag within this <channel> element
        index_elem = ch.find("index")
        
        # Find the <values> tag, which contains parameter entries like labels
        values_elem = ch.find("values")
        
        # Continue only if both index and values are found
        if index_elem is not None and values_elem is not None:
            label = None  # Placeholder for the channel label text

            # Search through each <entry> element under <values>
            for entry in values_elem.findall("entry"):
                # Each entry has a <key> and <value>
                key_elem = entry.find("key")
                value_elem = entry.find("value")
                
                # Check if this entry is the label for the channel
                if key_elem is not None and key_elem.text == "SW_PARAMETER_CH_LABEL":
                    # If found, extract the label text (safely)
                    label = value_elem.text.strip() if value_elem is not None else None
                    break  # No need to check further entries for this channel

            # If a label was found, store it in the dictionary with its index
            if label is not None:
                channels[f'Channel {int(index_elem.text)}'] = [label]

    # Print the resulting dictionary: {channel_index: label, ...}
    return channels

def readInScaleFactors(LSC,NaI,chLabels):
    
    with open(LSC) as f:
        next(f) #Skip the header
        
        for line in f:
            data = line.split(",")
            
            LSCScale = float(data[1])
         
    NaIScale = {}
    with open(NaI) as f:
        
        next(f)
        
        for line in f:
            data = line.split('\n')[0].split(',')


            NaIScale[f'{chLabels[f'Channel {data[0]}'][0]}'] = 1/float(data[3])
    
    return LSCScale,NaIScale


filepath = Path('/home/nick/PhD/KDK+/Pilot_exp/Pilot_exp_total_Data/Pilot_exp_total_data.root')

#Since all of the settings are the same between each day of the experiment I chose a random day to use as the settings file to get the file names. 
settingsFilePath = Path('/home/nick/PhD/KDK+/Pilot_exp/2026_09_04/2026_09_04_Pilot_experiment/settings.xml')
    
chLabels = ReadInChannelNames(settingsFilePath) #Create a directory for the channel number to channel name  

saveFilePath = filepath.parent / "Default_plots"

LSCScaleFP = Path("/home/nick/PhD/KDK+/Pilot_exp/Annulus_cal_data/Annulus_cal_figures/LSC_Calibration")
NaIScaleFP = Path("/home/nick/PhD/KDK+/Pilot_exp/Annulus_cal_data/Annulus_cal_figures/NaI_Annulus_fit_results.txt")


coincPairs = [[0,1,2,3],[0,1,4,5]]



# coincPairs = [[0,1,2],
#               [0,1,3],
#               [0,1,4],
#               [0,1,5],
#               [0,1,2,3],
#               [0,1,2,4],
#               [0,1,2,5],
#               [0,1,3,4],
#               [0,1,3,5],
#               [0,1,4,5]]

LSCScale,NaIScale = readInScaleFactors(LSCScaleFP,NaIScaleFP,chLabels)

totalData = []
for ch in coincPairs:
    NaICh = ch[2:]

    print(f"Analyzing coincidence pair: {ch}")
    totalData.append(coincData(file = filepath,channels = ch,chLabels = chLabels,saveFP=saveFilePath,NaICh = NaICh))

    
    totalData[-1].combineLSCSignal()
    totalData[-1].scaleTokeV(NaIScale,LSCScale)
    # totalData[-1].convertFlags()
    totalData[-1].calcDays()
    totalData[-1].calcTimeDiff()
    
    totalData[-1].cutData(TDiff = True,Energy = True,Pileup = False, Saturation = False)
    
    totalData[-1].createHistograms(H1D = True, H2D = True, Tdiff = True)
    
    totalData[-1].plot1DEnergyHist()
    totalData[-1].plot2DEnergyHist()
    totalData[-1].plotTimeDiffHist()
    
            
        