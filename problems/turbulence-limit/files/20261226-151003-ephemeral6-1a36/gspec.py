# G: two non-overlapping averaging windows (spectra fields 1379-1564, co-spectra 1581-1611) at y+=15
import numpy as np, sys
a=np.loadtxt(sys.argv[1],comments='#'); b=np.loadtxt(sys.argv[2],comments='#')
def var(x): n=np.rint(2*np.pi/x[:,1]); return np.sum(x[:,4]/n)
d=var(a)-var(b); T=6.99
print('sum nEzz/n spectra %.5f cospectra %.5f delta %.5f'%(var(a),var(b),d))
fa,fb=186/233,31/233
print('s (profile window = fields 1379-1611) %.4f'%(abs(d)*np.sqrt(T)/np.sqrt(1/fa+1/fb)))
print('s (profile window = spectra window)    %.4f'%(abs(d)/np.sqrt(1/T+1/(T*31/186))))
