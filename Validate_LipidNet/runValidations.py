from subprocess import call
from multiprocessing import Process
import sys

path = int(sys.argv[1])
mode = sys.argv[2]

'''
[0] Sphingolipid metabolism                	
[1] Steroid metabolism          	
[2] N-glycan degradation     	
[3] O-glycan metabolism   	
[4] Fatty acid oxidation 
[5] Phosphatidylinositol phosphate metabolism 
[6] Glycerophospholipid metabolism 
[7] Triacylglycerol synthesis 
[8] Eicosanoid metabolism 
[9] N-glycan synthesis 
[10] Fatty acid synthesis 
[11] Inositol phosphate metabolism 
[12] Glycosphingolipid metabolism
[13] N-glycan metabolism
'''

def func(arg1, arg2, arg3, arg4):
    arg1 = str(arg1)
    arg2 = str(arg2)
    arg3 = str(arg3)
    arg4 = str(arg4)
    call("python validateLipidNet.py " + arg1 + ' ' + arg2 + ' ' + arg3 + ' ' + arg4, shell=True)

if mode == 'HP':
    if __name__ == '__main__':
        jobs = []
        hyperparameter = 'THRESHOLD'
        for hpvalue in range(20, 26):
            p = Process(target=func, args = (path, mode, hyperparameter, hpvalue))
            jobs.append(p)
            p.start()
        p.join()
        print('FINISHED THRESHOLD ITERATION 1')
        p.close()

        jobs = []
        hyperparameter  = 'THRESHOLD'
        for hpvalue in range(26, 31):
            p = Process(target=func, args = (path, mode, hyperparameter, hpvalue))
            jobs.append(p)
            p.start()
        p.join()
        print('FINISHED THRESHOLD ITERATION 2')
        p.close()

        jobs = []
        hyperparameter = 'MAXIMAL_PATTERN_SIZE'
        for hpvalue in range(2, 7):
            p = Process(target=func, args = (path, mode, hyperparameter, hpvalue))
            jobs.append(p)
            p.start()
        p.join()
        print('FINISHED MAXIMAL PATTERN SIZE ITERATION')
        p.close()

        jobs = []
        hyperparameter = 'MAX_BACK_COUNT'
        for hpvalue in range(2, 9):
            p = Process(target=func, args = (path, mode, hyperparameter, hpvalue))
            jobs.append(p)
            p.start()
        p.join()
        print('FINISHED MAXIMUM BACK COUNT ITERATION')
        p.close()

elif mode == 'L0':
    if __name__ == '__main__':
        jobs = []
        for initial_iteration in range(0, 500, 100):
            p = Process(target=func, args = (path, mode, initial_iteration, ''))
            jobs.append(p)
            p.start()
        p.join()
        print('FINISHED iterations')
        p.close()
    
elif mode == 'DF':
    func(path, mode, '', '')
        

