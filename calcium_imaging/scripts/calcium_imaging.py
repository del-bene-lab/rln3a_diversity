import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

#This function computes the dF/F for all raw traces in a dataFrame. It removes the background variations found in a ROI taken outside of the fish (due to porjector light artefacts)

def dFoverF(dataf, background_trace, smooth=False, quantile=0.2):
    ret_dataf = pd.DataFrame()
    background = background_trace - background_trace.mean()
    for t in dataf.keys():

        Fc = dataf[t] - background

        F0 = Fc.quantile(quantile)
        dfof = (Fc - F0) / F0
        if smooth:
            dfof = gaussian_filter1d(dfof, smooth)
        ret_dataf[t] = dfof

    return ret_dataf
