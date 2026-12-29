import numpy as np
def huber_fit(A,y,k=1.5,it=50):
    w=np.ones(len(y))
    for _ in range(it):
        sw=np.sqrt(w); p,*_=np.linalg.lstsq(A*sw[:,None],y*sw,rcond=None)
        e=y-A@p; s=1.4826*np.median(np.abs(e-np.median(e)))
        u=np.abs(e)/(k*s); w=np.where(u<=1,1,1/u)
    # kovaryans (agirlikli)
    sw=np.sqrt(w); Aw=A*sw[:,None]; ew=e*sw
    s2=(ew@ew)/(len(y)-A.shape[1]); C=np.linalg.inv(Aw.T@Aw)*s2
    return p,np.sqrt(np.diag(C)),e,s
