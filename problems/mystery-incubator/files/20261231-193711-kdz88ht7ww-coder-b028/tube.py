from common import *
def rhs(l,p,s):
 u,v,z,ps,o=field(l,p,s,sub,count)
 g=n*(l+L);X,Y=metric(p)
 assert ps>92500 and z-o>500
 return (u*g.cos()+v*g.sin())/X/count,(v*g.cos()-u*g.sin()-R('4.1'))/Y/count
l,p=points[0]
count=8
for step in range(5172*count):
 s,sub=divmod(step,count)
 dl,dp=rhs(l,p,s)
 # candidate enclosure of the entire step
 a=l+R(0).union(dl)+R(0,3e-9)
 b=p+R(0).union(dp)+R(0,3e-9)
 dl,dp=rhs(a,b,s)
 assert a.contains_interior(l+R(0).union(dl)) and b.contains_interior(p+R(0).union(dp)),s
 l+=dl;p+=dp
 if step%2000==0:print(s,float(l.rad()*82000*180/R.pi()),float(p.rad()*111000*180/R.pi()))
print(l/D,p/D)
q=D*R('42.3087')
X,Y=metric(p.union(q))
def upper(l,p):
 return ((abs(l).upper()*X)**2+(abs(p).upper()*Y)**2).sqrt().upper()
print('station',upper(l+D*R('79.6467'),p-q))
assert upper(l+D*R('79.6467'),p-q)<2700
x,y=points[-1]
X,Y=metric(p.union(y))
print('line',upper(l-x,p-y))
