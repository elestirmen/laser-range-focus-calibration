import cv2, numpy as np, glob, sys, os, time
cv2.setNumThreads(1)
part,npart=int(sys.argv[1]),int(sys.argv[2])
W = os.path.join(os.environ.get('LRF_IS', '.'), '')  # alanın çalışma klasörü
fs=sorted(glob.glob(W+'img/*.JPG'))[part::npart]
sift=cv2.SIFT_create(nfeatures=6000, contrastThreshold=0.02)
t=time.time()
for i,f in enumerate(fs):
    out=W+'feat/'+os.path.basename(f)[:-4]+'.npz'
    if os.path.exists(out): continue
    im=cv2.imread(f,cv2.IMREAD_GRAYSCALE)
    kp,de=sift.detectAndCompute(im,None)
    de=de/ (de.sum(1,keepdims=True)+1e-7); de=np.sqrt(de)  # RootSIFT
    xy=np.array([k.pt for k in kp],np.float32)
    np.savez(out,xy=xy,de=de.astype(np.float16),sz=np.array([k.size for k in kp],np.float16))
    if i%50==0: print(part,i,len(fs),round(time.time()-t),flush=True)
print('BITTI',part,round(time.time()-t),flush=True)
