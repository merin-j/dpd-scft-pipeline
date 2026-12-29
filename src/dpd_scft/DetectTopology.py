import homcloud.interface
from logistro import parser
import numpy
import scipy.optimize
import sys
import os
import argparse
from dpd_scft import ReadRF as read_rf



def CalculateBettiNumber(PD, Cutoff, Mode):
    # Ordinary Betti numbers
    BettiNumber = 0
    Threshold = Cutoff
    for Pair in PD.pairs():
    
        if Mode == 'sub':
            
            if Pair.birth < Threshold and Pair.death > Threshold:
                BettiNumber += 1
        
        else:
        
            if Pair.birth > Threshold and Pair.death < Threshold:
                BettiNumber += 1 
   
    # Essential cycles
    for Birth in PD.essential_births:
    
        if Mode == 'sub':
            
            if Birth < Threshold:
                BettiNumber += 1
        
        else:
        
            if Birth > Threshold:
                BettiNumber += 1 

    return BettiNumber

#Homology calculations 
def HomologyCalculations(Data):
    homcloud.interface.PDList.from_bitmap_levelset(Data, periodicity = [True, True, True], mode = 'sublevel', save_to = "DataSub.pdgm")
    homcloud.interface.PDList.from_bitmap_levelset(Data, periodicity = [True, True, True], mode = 'superlevel', save_to = "DataSuper.pdgm")

    SubPDs   = homcloud.interface.PDList('DataSub.pdgm')
    SuperPDs = homcloud.interface.PDList('DataSuper.pdgm')

    os.remove('DataSub.pdgm')
    os.remove('DataSuper.pdgm')
    return SubPDs, SuperPDs


def CountBettiNumber(SubPDs ,SuperPDs, Threshold):
    # Count Betti numbers
    BettiNumbers = {}

    BettiNumbers['Beta0, sub'] = CalculateBettiNumber(SubPDs.dth_diagram(0), Threshold, 'sub')
    BettiNumbers['Beta1, sub'] = CalculateBettiNumber(SubPDs.dth_diagram(1), Threshold, 'sub')
    BettiNumbers['Beta2, sub'] = CalculateBettiNumber(SubPDs.dth_diagram(2), Threshold, 'sub')
                                    
    BettiNumbers['Beta0, super'] = CalculateBettiNumber(SuperPDs.dth_diagram(0), Threshold, 'super')
    BettiNumbers['Beta1, super'] = CalculateBettiNumber(SuperPDs.dth_diagram(1), Threshold, 'super')
    BettiNumbers['Beta2, super'] = CalculateBettiNumber(SuperPDs.dth_diagram(2), Threshold, 'super')
    return BettiNumbers
# Print Betti numbers


def AssignTopology(BettiNumbers):
# ExitMessage = True

    Report = {
    'SpherePacking': False, 
    'RodPacking'   : False,
    'SingleNetwork': False, 
    'DoubleNetwork': False, 
    'Lamellar'      : False
}

    for Combination in [['sub', 'super'], ['super', 'sub']]:
        i, j = Combination

        # Check for sphere packing
        if BettiNumbers['Beta0, {}'.format(i)] > 1 and \
            BettiNumbers['Beta1, {}'.format(i)] == 0 and \
            BettiNumbers['Beta2, {}'.format(i)] == 0 and \
            BettiNumbers['Beta0, {}'.format(j)] == 1 and \
            BettiNumbers['Beta1, {}'.format(j)] == 3 and \
            BettiNumbers['Beta2, {}'.format(j)] > 3:
            Report['SpherePacking'] = True

        # Check for hexagonal rods
        if BettiNumbers['Beta0, {}'.format(i)] > 0 and \
            BettiNumbers['Beta1, {}'.format(i)] > 1 and \
            BettiNumbers['Beta2, {}'.format(i)] == 0 and \
            BettiNumbers['Beta0, {}'.format(j)] == 1 and \
            BettiNumbers['Beta1, {}'.format(j)] > 3 and \
            BettiNumbers['Beta2, {}'.format(j)] > 1:
            Report['RodPacking'] = True
        
        # Check for double networks
        if BettiNumbers['Beta0, {}'.format(i)] == 2 and \
            BettiNumbers['Beta1, {}'.format(i)] > 2 and \
            BettiNumbers['Beta2, {}'.format(i)] == 0 and \
            BettiNumbers['Beta0, {}'.format(j)] == 1 and \
            BettiNumbers['Beta1, {}'.format(j)] > 1 and \
            BettiNumbers['Beta2, {}'.format(j)] > 0:
            Report['DoubleNetwork'] = True
        
        # Check for single networks
        if BettiNumbers['Beta0, {}'.format(i)] == 1 and \
            BettiNumbers['Beta1, {}'.format(i)] > 2 and \
            BettiNumbers['Beta2, {}'.format(i)] == 0 and \
            BettiNumbers['Beta0, {}'.format(j)] == 1 and \
            BettiNumbers['Beta1, {}'.format(j)] > 2 and \
            BettiNumbers['Beta2, {}'.format(j)] == 0:
            Report['SingleNetwork'] = True
            
        # Check for lamellar
        if BettiNumbers['Beta0, {}'.format(i)] > 0 and \
            BettiNumbers['Beta1, {}'.format(i)] > 0 and \
            BettiNumbers['Beta2, {}'.format(i)] > 0 and \
            BettiNumbers['Beta0, {}'.format(j)] > 0 and \
            BettiNumbers['Beta1, {}'.format(j)] > 0 and \
            BettiNumbers['Beta2, {}'.format(j)] > 0:
            Report['Lamellar'] = True
        
    for Key in Report.keys():
        if Report[Key]:
            return Key
            # ExitMessage = False



def WhichTopology(filename,  VolumeFraction,monomer_type='A'):
    R,x,y,z,dim,lattype,param_rf=read_rf.read_rgrid(filename)

    if monomer_type == 'A':
        values = R[:, :, :, 0]
    elif monomer_type == 'B':
        values = R[:, :, :, 1]


    Threshold = 1.0

    Data = numpy.array(values)

    while numpy.count_nonzero(Data > Threshold) / Data.size < VolumeFraction:
        Threshold -= 0.0001

    vf=numpy.count_nonzero(Data > Threshold) / Data.size
    #sys.stdout.write('Threshold: {:.4f} gives a volume fraction of: {:.4f}\n'.format(Threshold, vf))

    SubPDs, SuperPDs = HomologyCalculations(Data)
    BettiNumbers = CountBettiNumber(SubPDs, SuperPDs, Threshold)


    Report = AssignTopology(BettiNumbers)

    return Report   
    
# def main():
#     parser = argparse.ArgumentParser(description="Identify the topology of a structure from its RF file and log/thermo outputs.")
#     parser.add_argument(
#         "-f", "--filename", required=True,
#         help="Directory where the .rf file is located."
#     )
#     parser.add_argument(
#         "-m", "--monomer_type", default='A', choices=['A', 'B'],
#         help="Monomer type to analyze (A or B)."
#     )
#     parser.add_argument(
#         "-v", "--volume_fraction", type=float, required=True,
#         help="Target volume fraction for thresholding (e.g., 0.19)."
#     )
   
    


#     args = parser.parse_args()
#     filename = args.filename
#     monomer_type = args.monomer_type
#     VolumeFraction = args.volume_fraction

#     R,x,y,z,dim,lattype,param_rf=read_rf.read_rgrid(filename)

#     if monomer_type == 'A':
#         values = R[:, :, :, 0]
#     elif monomer_type == 'B':
#         values = R[:, :, :, 1]


#     Threshold = 1.0

#     Data = numpy.array(values)

#     while numpy.count_nonzero(Data > Threshold) / Data.size < VolumeFraction:
#         Threshold -= 0.0001

#     vf=numpy.count_nonzero(Data > Threshold) / Data.size
#     sys.stdout.write('Threshold: {:.4f} gives a volume fraction of: {:.4f}\n'.format(Threshold, vf))

#     SubPDs, SuperPDs = HomologyCalculations(Data)
#     BettiNumbers = CountBettiNumber(SubPDs, SuperPDs, Threshold)


#     Report = AssignTopology(BettiNumbers)

#     # sys.stdout.write('\nThe structure has:\n')

#     # for Key in BettiNumbers.keys():
#     #     sys.stdout.write('{}: {}\n'.format(Key, BettiNumbers[Key]))

#     # sys.stdout.write('\nThe identified topology is: {}\n'.format(Report))
#     return Report

# if __name__ == "__main__":    main()