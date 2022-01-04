#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jan 29 19:01:25 2020

@author: vipulsinghal
"""


import numpy as np
import math




# --------------------------------------------------------------- #
# 2020-01-20 (YYYY-MM-DD)
def generateCirc(rpix):
    """
    generate a circular kernel of radius rpix
    code adapted from 
    https://stackoverflow.com/questions/39272267/local-maxima-with-circular-window
    """
    kernel = np.zeros((2*rpix+1, 2*rpix+1))
    y,x = np.ogrid[-rpix:rpix+1, -rpix:rpix+1]
    mask2 = x**2 + y**2 <= rpix**2
    kernel[mask2] = 1
    return kernel
    
#%
# --------------------------------------------------------------- #
# 2020-01-20 (YYYY-MM-DD)

def _countLabels(kernel_mult):
    """
    for the current kernel (elementwise-multiplied with image cropped to the kernel dimensions), 
    return the counts of the various labels as a data frame. 
    INPUT: 
    - kernel_mult is the result of multiplying the kernel with the image, 
    and returning the result as a matrix of the same size as the kernel. 
    OUTPUT:
    - label_counts is a dictionary mapping the found labels to the counts of that label
    that kernel_mult. If no labels are found, an empty dictionary is returned. 
    """ 
    unique, counts = np.unique(kernel_mult, return_counts=True)
    unique.astype(int)
    label_counts = dict(zip(unique, counts))
    if 0 in label_counts:
        del label_counts[0]
    return label_counts # labelCounts # dict


def _computeWinner(label_counts):
    #debug
    """ 
    Just call out the winner from the label counts. In the event of a tie, return a string 'TIE'
    INPUT: 
    label_counts dictionary from the _countLabels function. 
    OUTPUT: 
    winner is an integer corresponding to the label of the winner, or an 'TIE' if there is a tie. 
    """
    if label_counts:
        # https://stackoverflow.com/questions/268272/getting-key-with-maximum-value-in-dictionary
        # https://discuss.codecademy.com/t/how-to-determine-the-maximum-number-from-a-list-of-numbers/365763
        sorted_labels = sorted(label_counts, key=lambda key: label_counts[key], reverse=True)
        # recall how lambda functions work: 
        # https://realpython.com/python-lambda/
        # >>> add_one = lambda x: x + 1
        # >>> add_one(2)
        # 3
        
        if len(sorted_labels)==1:
            winner_label = sorted_labels[0]
        else:
            if label_counts[sorted_labels[0]] == label_counts[sorted_labels[1]]:
                winner_label = float('nan') #'TIE' <--- remove all TIEs. 
            else:
                winner_label = sorted_labels[0]
            
            
        
        
    else:
        winner_label = float('nan')
        
        
        
    
    return winner_label # winner decision 
## A GREAT METRIC FOR SEGMENTATION AND REGISTRATION QUALITY IS 
# A HISTOGRAM OF SPOT COUNTS BY DISTANCE TO NEAREST CELL FOR EACH GENE. COOOLLLLLL!!
# ALSO A SUMMARY WITH ALL THE GENES TOGETHER. 
## NEXT ONE IS TO TELL THE SUBCELLULAR LOCALIZATION OF GENES. OH THAT IS COOL. 
# MEMBRANE ASSOCIATED VS NULCEAR ASSOCIATED VS UNIF ETC. THAT IS VERY COOL. 
# SO THE WAY TO DO THIS IS TO DO AN EDGE DETECTION ON THE SEGMENTATION BLOBS, AND THE
# TO COMPUTE THE DISTANCES OF A BLOBS ASSOCIATED SPOTS TO THE BOUNDARY. SIMILARLY, THE 
# DISTANCE OF THE SPOTS FROM THAT BLOB'S CENTROID. ALL THIS CAN BE PLOTTED AS HISTOGRAMS. 
# FINALLY, WE CAN ALSO NORMALIZE THE DISTANCES FROM THE CENTROID TO THE BOUNDARY, AND COMPUTE
# WEHRE ON THE [0, 1] INTERVAL THE SPOT LIES. WE CAN PLOT THESE FOR EACH GENE, EACH CELL TYPE, 
# EACH WHATEVER. SEE HOW A GENES DISTRIBUTION CHANGES ACROSS CELL TYPES OR ACROSS SPATIAL DOMAINS, 
# OR ACROSS SAMPLE TYPES (CASE/CONTROL) WHATEVER ELSE. WE CAN USE THE HYPOTHESIS 
# TESTING FRAMEWORK TO IDENTIFY WHEN THERE ARE SIGNIFICANT EFFECTS. 

# for a set of spots, crop out the images of length rpix*2+1 centered at the spot, and pass them to 
# the computeLabel function in parallel. it will return the labels for each of these spots. 

def computeLabel(spot_crop):
    """
    Overall function for computing the label associated with a spot. 
    
    Calls the other functions like _countLabels, _computeWinner
    
    spot_crop is the image crop centered at the current spot 
    The (half of) the size of spot_crop side is assumed to be the max radius we care about. 
    
    The decision algorithm must be called on this spot_crop. 
    the spot_crop size must be an odd number, since we assume symmetric circles, 
    and it must be a square matrix. 
    
    """
    
    # error check the spot_crop size. Must be an odd number of pixels, and a square. 
    assert (spot_crop.shape[0] == spot_crop.shape[1]), "Square spot_crop expected."
    assert (spot_crop.shape[1] & 1), "The spot_crop side must be of an odd number of pixels." 
    # (checks odd. can use modulo 2 as well.
    # not (spot_crop.shape[1] % 2 == 0). 
    # which is not too much slower, and is more explicit 
    # Explicit is better than implicit -- The Zen of Python.)
    
    # if there are no labels in the spot_crop, then reject this spot with the label 'none'
    # compute the max stats
    ksize = np.floor(spot_crop.shape[0]/2).astype(int)
    max_circ = generateCirc(ksize)
    max_mult_ker = np.multiply(spot_crop, max_circ)
    spot_dist = 1000

    if (np.sum(max_mult_ker) == 0):
        spot_label = ' '.join(('EMPTY_IN_', str(ksize), '_PIXEL_RADIUS'))
        # https://stackoverflow.com/questions/26658833/best-method-for-building-strings-in-python/26658871
        label_type = type(spot_label)
    else: 
        # compute the stats when the kernel radius is 1 pix
        min_circ = generateCirc(1)
        min_ix = ksize-1
        max_ix = ksize+1+1
        min_mult_ker = np.multiply(
            spot_crop[min_ix:max_ix, min_ix:max_ix], 
            min_circ)
        # there are three possibilities of what the _computeWinner can return
        min_label_counts = _countLabels(min_mult_ker) # 0 or cell ID labels
        min_winner_label = _computeWinner(min_label_counts) 
        # The 'TIE' string, 
        # or a single label, 
        # or a float('nan') if there are no labels in this spot_crop size. 

        # start the algorithm at the midpoint between the radius 1 pixel, 
        # and the max radius (ksize), rounded down
        # GOAL: find the smallest possible non ambiguous circle. 
        max_label_counts = _countLabels(max_mult_ker)
        max_winner_label = _computeWinner(max_label_counts)
        
        # if tie, label as TIE_AT_rpix
        if (max_winner_label == "TIE"):
            # it might be possible that there is a TIE at a large spot_crop, but a decision at a smaller one. 
            # if The largest spot_crop has a TIE, then flag this spot, and get it ready for secondary (slow)
            # processing. 
            # Secondary processing will be written in a future release:

            # --------------------------- # 
            # !TODO [secondary processing]
            # --------------------------- # 
            # output a list of spots wich a TIE at the max spot_crop size. 
            # Use bisection search to quickly find the smallest nonzero circular window. 
            # then linearly go from that window to the full spot_crop and see if any non-TIE 
            # window sizes exist. 
            # if they do, the decision is made
            # if they dont, then flag this as a true TIE, and report out. 
            # have a utility function for doubling the window size and rerunning these true ties. 
            # if TIE even then, then double again. Then go again. Do until satisfied. 
            # I think a single doubling is enough. Then just reject these spots, and return an image with these
            # spots marked out. 

            spot_label == ' '.join(('TIE_AT_', str(ksize)))
            
            if (not math.isnan(min_winner_label)):
                if (isinstance(min_winner_label,  (int, float))): # note that float('nan') is a float!
                    _checkLabel(min_winner_label)
                    raise Exception('The max spot_crop gives a tie, but the min spot_crop gives a label winner')
            # no need to have decidable_inf or undecidable_sup variables.  
        else: # max not a tie--ALGO RUNS HERE.
            if not math.isnan(min_winner_label) and (isinstance(min_winner_label,  (int, float))): # min not TIE
                _checkLabel(min_winner_label)
                # min not a tie
                spot_label = min_winner_label
                decidable_inf = 1
                undecidable_sup = 'UNDEFINED'
                

            else: # min_winner_label is a TIE or a float('nan')
                undecidable_sup = 1 # supremum of the undecdable kernels
                decidable_inf = ksize # infimum of the decidable kernels
                last_size = 1
                next_size = (np.floor((decidable_inf-undecidable_sup)/2)+undecidable_sup).astype(int)
                while decidable_inf > undecidable_sup + 1: #next_size > last_size:
                    next_circ = generateCirc(next_size)
                    min_ix = ksize - next_size
                    max_ix = ksize + next_size + 1
                    next_ker = spot_crop[min_ix:max_ix, min_ix:max_ix]
                    next_mult = np.multiply(next_ker, next_circ)
                    next_counts = _countLabels(next_mult)
                    next_winner_label = _computeWinner(next_counts)
#                    if isinstance(next_winner_label, str):
                        #print(next_winner_label)
                        #print(next_size)
                        
                    if (not math.isnan(next_winner_label)) and (isinstance(next_winner_label, (float, int))):
                        _checkLabel(next_winner_label)
                        #print('curr window int, making decidable window smaller to:')
                        decidable_inf = next_size
                        #print(decidable_inf)
                    else:
                        if (next_winner_label=='TIE') or (math.isnan(next_winner_label)):
                            undecidable_sup = next_size
                            #print('curr window tie or nan, making undecidable window larger to:')
                            #print(undecidable_sup)
                        else:
                            raise Exception('What happened?')
                    last_size = next_size
                    next_size = (np.floor((decidable_inf-undecidable_sup)/2)+undecidable_sup).astype(int)
                final_circ = generateCirc(decidable_inf)
                min_ix = ksize - decidable_inf
                max_ix = ksize + decidable_inf + 1
                final_ker = spot_crop[min_ix:max_ix, min_ix:max_ix]
                final_mult = np.multiply(final_ker, final_circ)
                final_counts = _countLabels(final_mult)
                spot_label = _computeWinner(final_counts)
                
            spot_dist = decidable_inf
    return spot_label, spot_dist


def _checkLabel(cell_label):
    if (not math.isnan(cell_label)):
        if (isinstance(cell_label,  float)):
            if (not cell_label.is_integer()):
                raise Exception('A non integer, non-nan, floating point numeric label was found.') 
    return
       


def brClip(img, brcut):
    """img is a 2D numpy array. brcut is a brightness cut value between 0 and 1. 
    The function returns an image with the pixels with values above brcut*max_image_pixel_value set to
    brcut*max_image_pixel_value """
    
    imgmx = np.max(np.max(img))
    img2 = np.copy(img)
    img2[img2>brcut*imgmx] = brcut*imgmx
    return img2
 
    

# shuffle_labels was written by Mike Huang!    
def shuffle_labels(seg):
    img_unique = np.unique(seg)[1:]
    randlist  = list(range(img_unique.shape[0]))
    np.random.shuffle(randlist)
    label_dict = {}
    label_dict[0] = 0
    for i,n in enumerate(img_unique):
        label_dict[n] = randlist[i]

    for i in range(seg.shape[0]):
        for j in range(seg.shape[1]):
            seg[i,j] = label_dict[seg[i,j]]
    return seg
