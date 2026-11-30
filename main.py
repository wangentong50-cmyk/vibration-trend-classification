import json,os,math
from statistics import median as M
I='insufficient_data'
def Q(a,p):s=sorted(a);return s[int(p*~-len(s))]if s else 0
L=lambda a:Q(a,.7)
B2=lambda u:(1,min(u,0),max(u,0))
B3=lambda u:(1,max(u,0),(u>0)*u*u)
B4=lambda u:(1,min(u,0),max(u,0),(u>0)*u*u)
S=lambda y:[M(y[max(0,i-1):i+2])for i in range(len(y))]
D=lambda q:Q(q,.75)-Q(q,.25)if len(q)>=6 else 0
def F(v,t):
 n=len(v)
 if n<3:return[1]*n
 s=sorted(v);g=sorted(((r,i)for i in range(n-1)if s[i]>0 and(r:=s[i+1]/s[i])>1.5),reverse=1)
 for r,i in g:
  lo,hi=s[i],s[i+1];u=s[i+1:];h=(lo*hi)**.5;z=[x>h for x in v]
  if lo<.15 and M(u)>2.5*lo:return z
  if r>3 and i+1<.4*n and lo<.5*M(u):
   if t:
    a=[x for x,y in zip(t,v)if y<=h];b=[x for x,y in zip(t,v)if y>h]
    if a and b and(max(a)<min(b)or min(a)>max(b)):continue
   return z
 return [1]*n
def G(y):
 return[i for i in range(len(y))if(len(nb:=y[max(0,i-2):i]+y[i+1:i+3])<2 or abs(y[i]-(m:=M(nb)))<=.45 or sum(abs(x-m)<.25 for x in nb)<3)]
def V(A):
 n=len(A)
 for c in range(n):
  p=max(range(c,n),key=lambda r:abs(A[r][c]))
  if abs(A[p][c])<1e-12:return
  A[c],A[p]=A[p],A[c]
  for r in range(n):
   if r!=c:
    f=A[r][c]/A[c][c]
    for k in range(c,n+1):A[r][k]-=f*A[c][k]
 return[A[r][n]/A[r][r]for r in range(n)]
H=lambda t,y:(y[-1]-y[0])/(t[-1]-t[0])if t[-1]>t[0]else 0
def J(pt,T,bs):
 B=[bs(t-T)for t,y in pt];n=len(B[0])
 A=[[sum(b[r]*b[c]for b in B)for c in range(n)]+[sum(b[r]*y for b,(t,y)in zip(B,pt))]for r in range(n)]
 x=V(A)
 return x and(sum((y-sum(x[k]*b[k]for k in range(n)))**2 for b,(t,y)in zip(B,pt)),x)
G3=lambda b,q,lo:(-b+(b*b+4*q*lo)**.5)/(2*q)if q>1e-9 else(lo/b if b>1e-9 else None)
def W(t,y,lp,th,sg,an,rf):
 n=len(t)
 if n<12 or an<=0:return
 sm=S(y)
 lo=max(t[0],rf-45);hi=min(t[-1],rf+25)
 ix=[i for i in range(n)if lo<=t[i]<=hi]
 if len(ix)<12:return
 ix=ix[::max(1,len(ix)//200)]
 cd=[t[i]for i in ix if t[an]-25<=t[i]<=rf]
 if not cd:return
 cd=cd[::max(1,len(cd)//40)]
 pt=[(t[i],sm[i])for i in ix];e=t[ix[-1]];bs=None;g3=max(.03,2*sg)
 for T in cd:
  r=J(pt,T,B2)
  if r and(c:=r[1][2])>r[1][1]and c>0 and c*(e-T)>=.5*th and(bs is None or r[0]<bs[0]):bs=(r[0],T,c)
 if bs is None:return
 def gr(b,a,c):
  o=[];Tg=-(-(t[an]-25)//1)
  while Tg<=rf:
   pn=sum(t<Tg for t,_ in pt)
   if pn>=4 and len(pt)-pn>=5:
    r=J(pt,Tg,b)
    if r and(d:=e-Tg)and(x:=r[1])[a]>=0 and x[c]>=0 and d*(x[a]+x[c]*d)>=.5*th:o.append((r[0],Tg,x))
   Tg+=1
  return o
 def po(o,b,a,c,fc):
  if o and(fm:=min(o)[0])<=fc*bs[0]:
   nf=[f for f in o if f[0]<=1.1*fm];tf=sum(f[1]for f in nf)/len(nf)
   r=J(pt,tf,b)
   if r:
    if rf-tf<=min(18,(G3(r[1][a],r[1][c],g3)or 18)+4):return tf
 for b,a,c,fc in((B3,1,2,1.1),(B4,2,3,.85)):
  if(tf:=po(gr(b,a,c),b,a,c,fc))!=None:return tf
 return bs[1]if rf-bs[1]<=min(18,g3/max(bs[2],.001)+4)else None
def R(ts,ys,tg):
 if len(ts)<5:return
 r=J(list(zip(ts,ys)),ts[0],lambda u:(1,u,u*u))
 if not r:return
 a,b,c=r[1];A0=a-tg
 if abs(c)<1e-12:return[-A0/b]if abs(b)>1e-12 else[]
 d=b*b-4*c*A0
 if d<0:return[]
 return[(-b+s*d**.5)/(2*c)for s in(-1,1)]
def A(t,y,k,p,th,sg):
 sm=S(y)
 iq=D(y[:k]);a=0
 for i in range(k):
  if sm[i]<=p+.5*max(th,3.5*sg,iq):a=i
 return a
def X(z,h,i,s,r):
 j=i;d=0
 while 0<=j<len(z):
  if z[j]>h:j+=s;d*=1-r
  elif d==0 and 0<=j+s<len(z) and z[j+s]>h:j+=s;d=1
  else:break
 return j
def E(t,y,lv,th):
 eps=[];j=0;n=len(t);h=lv+th
 while j<n:
  if y[j]<=h:j+=1;continue
  s=j;j=s+1+X(y[s+1:],h,0,1,1)
  r=[x for x in range(s,j)if y[x]>h]
  if len(r)>=3 and (sp:=t[r[-1]]-t[r[0]])>=2 and(len(r)>=4 or sp>=4):eps+=[(t[r[0]],t[r[-1]])]
 return eps
def P(t,y,k,p,th):
 h=p+th
 if len(y)-k<5:return 0
 w=max(range(len(y)-k-4),key=lambda j:M(y[k+j:k+j+5]))
 if M(y[k+w:k+w+5])<=h:return 0
 lo=X(y[k:k+w],h,w-1,-1,1)+1
 hi=w+4+X(y[k+w+5:],h,0,1,1)
 r=[j for j in range(lo,hi+1)if y[k+j]>h]
 return len(r)>=3 and(sp:=t[k+r[-1]]-t[k+r[0]])>=2 and(len(r)>=4 or sp>=4)
def C(t,y,th,sg):
 n=len(t);b=L(y[:max(6,n-5)]);j=X(y,b+th,n-1,-1,0)
 if 2<=n-1-j<=5:
  f=j+1
  if f>0 and t[-1]-.5*(t[f-1]+t[f])<7 and L(y[:f])<L(y[f:])-th:return I,None
 return "no_change",None
def O(t,y,k,p,q,th,sg,quad=False):
 iq=D(y[:k])
 cr=max(th,3.5*sg,iq);gp=q-p
 dl=max(min(cr,.5*gp)if gp>0 else cr,.02)
 sm=S(y)
 an=A(t,y,k,p,th,sg);lo=min(dl,max(.03,2*sg))
 for i in range(max(0,an),len(y)-1):
  if sm[i]>=p+lo and sm[i+1]>=p+lo:
   if quad:
    j0=max(0,an-2);j1=min(len(y),i+5)
    r=R(t[j0:j1],sm[j0:j1],p)
    if r:
     for u in sorted(r):
      rt=t[j0]+u
      if max(t[0],t[an]-5)-1e-9<=rt<=t[i]+1e-9:
       if t[i]-rt<=20:return rt
       break
   j0=max(0,i-1);j1=min(len(y)-1,i+2);sl=H(t[j0:j1],sm[j0:j1])
   if sl>.002:return max(t[an],t[i]-min(3,lo/sl))
   return t[i]
 st=max(0,k-2)
 for i in range(st,len(y)-1):
  if sm[i]>=p+dl and sm[i+1]>=p+dl:return t[i]
 if sm[-1]>=p+dl:return t[-1]
 return t[k]
def K(t,v):
 y=[math.log10(x) if x>0 else -6 for x in v]
 a=F(v,t);at,ay=[[z for z,f in zip(s,a)if f]for s in(t,y)]
 if len(at)<15 or at[-1]-at[0]<14:return I,None
 kp=G(ay);ct,cy=[[z[i]for i in kp]for z in(at,ay)]
 if len(ct)<15 or ct[-1]-ct[0]<14:return I,None
 dy=[abs(b-a)for a,b in zip(cy,cy[1:])];sg=max(.005,1.4826*M(dy)/2**.5);th=max(.07,3.5*sg);m=len(ct)
 cd=range(m)
 if m>120:
  st=m/120;cd=sorted({int(k*st)for k in range(120)})
 best=None
 for k in cd:
  py=cy[:k];qy=cy[k:]
  if k<6 or m-k<7 or ct[k-1]-ct[0]<10 or ct[-1]-ct[k]<14:continue
  py=py[::max(1,k//250)];qy=qy[::max(1,(m-k)//250)]
  lp=L(py);th3=max(1,len(qy)//3)
  e=L(qy[:th3])-lp;l=L(qy[-th3:])-lp;pk=e
  jp=0
  if k>=5 and k+5<=m:jp=max(0,M(cy[k:k+5])-M(cy[k-5:k]))
  sc=max(pk,l)+.5*jp
  if best is None or sc>best[0]:best=(sc,k)
 if best is None or best[0]<th:return C(ct,cy,th,sg)
 _,k=best
 lp=L(cy[:k]);an=A(ct,cy,k,lp,th,sg)
 if an+1>=6 and an+1<k:k=an+1
 lp=L(cy[:k]);qt,qy=ct[k:],cy[k:];th3=max(1,len(qy)//3)
 e=L(qy[:th3])-lp;l=L(qy[-th3:])-lp;pk=e
 el=sum(z>lp+th for z in qy)
 if el>=3:pk=max(pk,max(M(qy[j:j+5]) for j in range(len(qy)-4))-lp)
 sl=H(qt[th3:],qy[th3:])
 fr=sum(z>lp+.5*th for z in qy)/len(qy)
 oo=lambda qu=False:O(ct,cy,k,lp,lp+l,th,sg,qu)
 if pk>=th and l<.65*pk:
  if P(ct,cy,k,lp,th) and len(E(ct,cy,lp+max(th,.5*pk),th))<2:
   return 'spike_recovery',oo()
  return C(ct,cy,th,sg)
 if l>=th and fr>=.4 and (l>e+.1 or (sl>0 and sl*(qt[-1]-qt[th3])>.15) or (l>e+.07 and sl>.002)):
  on=oo(True);rf=W(ct,cy,lp,th,sg,an,on)
  return 'sustained_rise',rf if rf!=None else on
 if (e>=th or l>=th) and fr>=.4:
  hy=qy[len(qy)//2:];bk=sum(z<=lp+th for z in hy)
  if bk/len(hy)<.25:
   return 'step_stable',oo()
 return C(ct,cy,th,sg)
def main():
 g=os.getenv;i=g("MAKEFUN_INPUT_DIR","/input");o=g("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(o,exist_ok=True)
 for f in sorted(x for x in os.listdir(i)if x[-3:]=='.in'):
  d=json.load(open(i+'/'+f));t,v=d["timestamps"],d["values"]
  lb,on=K(t,v)
  if lb[0]=='s':on=min(max(on,t[0]),t[-1])
  json.dump({"label":lb,"onset_time":on},open(o+"/"+f[:-3]+".out","w"))
main()
