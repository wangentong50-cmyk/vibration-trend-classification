import json,os
from math import*
I='insufficient_data';R1='sustained_rise';R2='step_stable';R3='spike_recovery'
def M(a):
 s=sorted(a);n=len(s)
 return s[n//2] if n%2 else (s[n//2-1]+s[n//2])/2
def Q(a,p):
 s=sorted(a);n=len(s)
 return s[int(p*(n-1))] if s else 0
def L(a):return Q(a,.7)
def F(v,t):
 n=len(v)
 if n<3:return [1]*n
 s=sorted(v);g=sorted(((s[i+1]/s[i],i) for i in range(n-1) if s[i]>0 and s[i+1]/s[i]>1.5),reverse=True)
 for r,i in g:
  lo,hi=s[i],s[i+1];u=s[i+1:];d=s[:i+1];h=(lo*hi)**.5
  if d[-1]<.15 and M(u)>2.5*d[-1]:return [x>h for x in v]
  if r>3 and len(d)<.4*n and d[-1]<.5*M(u):
   if t:
    a=[t[j] for j in range(n) if v[j]<=h];b=[t[j] for j in range(n) if v[j]>h]
    if a and b and (max(a)<min(b) or min(a)>max(b)):continue
   return [x>h for x in v]
 return [1]*n
def G(y):
 k=[]
 for i in range(len(y)):
  nb=[y[j] for j in (i-2,i-1,i+1,i+2) if 0<=j<len(y)]
  if len(nb)<2:k.append(i);continue
  m=M(nb)
  if abs(y[i]-m)<=.45 or sum(abs(x-m)<.25 for x in nb)<3:k.append(i)
 return k
def V(A,b):
 n=len(b);A=[r[:]+[b[i]] for i,r in enumerate(A)]
 for c in range(n):
  p=max(range(c,n),key=lambda r:abs(A[r][c]))
  if abs(A[p][c])<1e-12:return None
  A[c],A[p]=A[p],A[c]
  for r in range(c+1,n):
   f=A[r][c]/A[c][c]
   for k in range(c,n+1):A[r][k]-=f*A[c][k]
 x=[0]*n
 for r in range(n-1,-1,-1):x[r]=(A[r][n]-sum(A[r][k]*x[k] for k in range(r+1,n)))/A[r][r]
 return x
def H(t,y):
 n=len(t)
 if n>150:
  st=n/150;t=[t[int(k*st)] for k in range(150)];y=[y[int(k*st)] for k in range(150)];n=len(t)
 s=sorted((y[j]-y[i])/(t[j]-t[i]) for i in range(n) for j in range(i+1,n) if t[j]>t[i])
 return M(s) if s else 0
def J(pt,T,bs):
 n=len(bs(0.));S=[[0.]*n for _ in range(n)];Rr=[0.]*n
 for t,y in pt:
  b=bs(t-T)
  for r in range(n):
   Rr[r]+=b[r]*y
   for c in range(n):S[r][c]+=b[r]*b[c]
 x=V(S,Rr)
 if x is None:return None
 return sum((y-sum(x[k]*bs(t-T)[k] for k in range(n)))**2 for t,y in pt),x
def G3(b,q,lo):
 if q>1e-9:
  d=b*b+4*q*lo
  if d<0:return None
  u=(-b+d**.5)/(2*q)
  return u if u>=0 else None
 if b>1e-9:return lo/b
 return None
def W(t,y,lp,th,sg,an,rf):
 n=len(t)
 if n<12 or an<=0:return None
 sm=[M(y[max(0,i-1):i+2]) for i in range(n)]
 lo=max(t[0],rf-45);hi=min(t[-1],rf+25)
 ix=[i for i in range(n) if lo<=t[i]<=hi]
 if len(ix)<12:return None
 ix=ix[::max(1,len(ix)//200)]
 cd=[t[i] for i in ix if t[an]-25<=t[i]<=rf]
 if not cd:return None
 cd=cd[::max(1,len(cd)//40)]
 pt=[(t[i],sm[i]) for i in ix];bs=None
 for T in cd:
  r=J(pt,T,lambda u:(1,u if u<0 else 0,u if u>=0 else 0))
  if not r:continue
  s,x=r
  if x[2]<=x[1] or x[2]<=0 or x[2]*(pt[-1][0]-T)<.5*th:continue
  if bs is None or s<bs[0]:bs=(s,T,x[2])
 if bs is None:return None
 def grid(bs,gu):
  out=[];Tg=ceil(t[an]-25)
  while Tg<=rf:
   pn=sum(1 for tt,_ in pt if tt<Tg);qn=sum(1 for tt,_ in pt if tt>=Tg)
   if pn>=4 and qn>=5:
    r=J(pt,Tg,bs)
    if r:
     s,x=r
     if gu(x,Tg):out.append((s,float(Tg),x))
   Tg+=1
  return out
 fl=grid(lambda u:(1,u if u>=0 else 0,u*u if u>=0 else 0),lambda x,T:x[1]>=0 and x[2]>=0 and (x[1]*(pt[-1][0]-T)+x[2]*(pt[-1][0]-T)**2)>=.5*th)
 if fl and min(f[0] for f in fl)<=1.1*bs[0]:
  fm=min(f[0] for f in fl);nf=[f for f in fl if f[0]<=1.1*fm];tf=sum(f[1] for f in nf)/len(nf)
  r=J(pt,tf,lambda u:(1,u if u>=0 else 0,u*u if u>=0 else 0))
  if r:
   _,x=r;lg=G3(x[1],x[2],max(.03,2*sg));cp=18 if lg is None else min(18,lg+4)
   if rf-tf<=cp:return tf
 qd=grid(lambda u:(1,u if u<0 else 0,u if u>=0 else 0,u*u if u>=0 else 0),lambda x,T:x[2]>=0 and x[3]>=0 and (x[2]*(pt[-1][0]-T)+x[3]*(pt[-1][0]-T)**2)>=.5*th)
 if qd:
  qm=min(q[0] for q in qd)
  if qm<=.85*bs[0]:
   nq=[q for q in qd if q[0]<=1.1*qm];tq=sum(q[1] for q in nq)/len(nq)
   r=J(pt,tq,lambda u:(1,u if u<0 else 0,u if u>=0 else 0,u*u if u>=0 else 0))
   if r:
    _,x=r;lg=G3(x[2],x[3],max(.03,2*sg));cp=18 if lg is None else min(18,lg+4)
    if rf-tq<=cp:return tq
 lg=max(.03,2*sg)/max(bs[2],.001)
 return bs[1] if rf-bs[1]<=min(18,lg+4) else None
def R(ts,ys,tg):
 n=len(ts)
 if n<5:return None
 r=J(list(zip(ts,ys)),ts[0],lambda u:(1,u,u*u))
 if not r:return None
 _,x=r;a,b,c=x;A0=a-tg
 if abs(c)<1e-12:
  return [-A0/b] if abs(b)>1e-12 else []
 d=b*b-4*c*A0
 if d<0:return []
 q=d**.5
 return [(-b-q)/(2*c),(-b+q)/(2*c)]
def A(t,y,k,p,th,sg):
 sm=[M(y[max(0,i-1):i+2]) for i in range(len(y))]
 pr=y[:k]
 iq=Q(pr,.75)-Q(pr,.25) if len(pr)>=6 else 0
 dl=max(th,3.5*sg,iq);a=0
 for i in range(min(k,len(y))):
  if sm[i]<=p+.5*dl:a=i
 return a
def E(t,y,lv,th):
 eps=[];j=0;n=len(t)
 while j<n:
  if y[j]<=lv+th:j+=1;continue
  s=j;d=0;j+=1
  while j<n:
   if y[j]>lv+th:d=0;j+=1
   elif d==0 and j+1<n and y[j+1]>lv+th:d=1;j+=1
   else:break
  r=[x for x in range(s,j) if y[x]>lv+th]
  if len(r)>=3 and t[r[-1]]-t[r[0]]>=2 and (len(r)>=4 or t[r[-1]]-t[r[0]]>=4):eps.append((t[r[0]],t[r[-1]]))
 return eps
def P(t,y,k,p,th):
 if len(y[k:])<5:return 0
 w=max(range(len(y[k:])-4),key=lambda j:M(y[k+j:k+j+5]))
 if M(y[k+w:k+w+5])<=p+th:return 0
 lo=w;d=0
 while lo-1>=0:
  if y[k+lo-1]>p+th:lo-=1;d=0
  elif d==0 and lo-2>=0 and y[k+lo-2]>p+th:lo-=1;d=1
  else:break
 hi=w+4;d=0
 while hi+1<len(y[k:]):
  if y[k+hi+1]>p+th:hi+=1;d=0
  elif d==0 and hi+2<len(y[k:]) and y[k+hi+2]>p+th:hi+=1;d=1
  else:break
 r=[j for j in range(lo,hi+1) if y[k+j]>p+th]
 if len(r)<3:return 0
 sp=t[k+r[-1]]-t[k+r[0]]
 return sp>=2 and (len(r)>=4 or sp>=4)
def C(t,y,th,sg):
 n=len(t);b=L(y[:max(6,n-5)]);j=n-1;d=0
 while j>=0:
  if y[j]>b+th:j-=1
  elif d==0 and j>0 and y[j-1]>b+th:d+=1;j-=1
  else:break
 tl=n-1-j
 if 2<=tl<=5:
  f=j+1
  if f>0 and t[-1]-.5*(t[f-1]+t[f])<7:
   el=y[:f]
   if el and L(el)<L(y[f:])-th:return I,None
 return "no_change",None
def O(t,y,k,p,q,th,sg,quad=False):
 pr=y[:k]
 iq=Q(pr,.75)-Q(pr,.25) if len(pr)>=6 else 0
 cr=max(th,3.5*sg,iq);gp=q-p
 dl=min(cr,.5*gp) if gp>0 else cr;dl=max(dl,.02)
 sm=[M(y[max(0,i-1):i+2]) for i in range(len(y))]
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
   j0=max(0,i-1);j1=min(len(y)-1,i+2);sl=0
   if j1>j0 and t[j1]>t[j0]:sl=(sm[j1]-sm[j0])/(t[j1]-t[j0])
   if sl>.002:return max(t[an],t[i]-min(3,lo/sl))
   return t[i]
 st=max(0,k-2)
 for i in range(st,len(y)-1):
  if sm[i]>=p+dl and sm[i+1]>=p+dl:return t[i]
 if sm and sm[-1]>=p+dl:return t[-1]
 return t[k]
def K(t,v):
 n=len(t)
 if n==0:return I,None
 y=[log10(x) if x>0 else -6 for x in v]
 a=F(v,t);at=[t[i] for i in range(n) if a[i]];ay=[y[i] for i in range(n) if a[i]]
 if len(at)<15 or at[-1]-at[0]<14:return I,None
 kp=G(ay);ct=[at[i] for i in kp];cy=[ay[i] for i in kp]
 if len(ct)<15 or ct[-1]-ct[0]<14:return I,None
 dy=[abs(cy[i+1]-cy[i]) for i in range(len(cy)-1)];sg=max(.005,1.4826*M(dy)/1.41421356) if len(cy)>2 else .02;th=max(.07,3.5*sg);m=len(ct)
 cd=list(range(m))
 if m>120:
  st=m/120;cd=sorted(set(int(k*st) for k in range(120)))
 best=None
 for k in cd:
  pt,py=ct[:k],cy[:k];qt,qy=ct[k:],cy[k:]
  if len(pt)<6 or len(qt)<7 or pt[-1]-pt[0]<10 or qt[-1]-qt[0]<14:continue
  sp=max(1,len(py)//250);py=py[::sp];sq=max(1,len(qy)//250);qy=qy[::sq]
  lp=L(py);qs=qy;th3=max(1,len(qs)//3)
  e=L(qs[:th3])-lp;l=L(qs[-th3:])-lp;pk=e
  jp=0
  if k>=5 and k+5<=len(cy):jp=max(0.,M(cy[k:k+5])-M(cy[k-5:k]))
  sc=max(pk,l)+.5*jp
  if best is None or sc>best[0]:best=(sc,k)
 if best is None or best[0]<th:return C(ct,cy,th,sg)
 _,k=best
 lp=L(cy[:k]);an=A(ct,cy,k,lp,th,sg)
 if an+1>=6 and an+1<k:k=an+1
 lp=L(cy[:k]);qt,qy=ct[k:],cy[k:];th3=max(1,len(qy)//3)
 e=L(qy[:th3])-lp;l=L(qy[-th3:])-lp;pk=e
 el=sum(1 for z in qy if z>lp+th)
 if el>=3:pk=max(pk,max(M(qy[j:j+5]) for j in range(len(qy)-4))-lp)
 sl=H(qt[th3:],qy[th3:])
 fr=sum(1 for z in qy if z>lp+.5*th)/max(1,len(qy))
 if pk>=th and l<.65*pk:
  if P(ct,cy,k,lp,th) and len(E(ct,cy,lp+max(th,.5*pk),th))<2:
   return R3,O(ct,cy,k,lp,lp+l,th,sg)
  return C(ct,cy,th,sg)
 if l>=th and fr>=.4 and (l>e+.1 or (sl>0 and sl*(qt[-1]-qt[th3])>.15) or (l>e+.07 and sl>.002)):
  on=O(ct,cy,k,lp,lp+l,th,sg,True);rf=W(ct,cy,lp,th,sg,an,on)
  return R1,rf if rf is not None else on
 if (e>=th or l>=th) and fr>=.4:
  hy=qy[len(qy)//2:];bk=sum(1 for z in hy if z<=lp+th)
  if len(qy)<4 or bk/len(hy)<.25:
   return R2,O(ct,cy,k,lp,lp+l,th,sg)
 return C(ct,cy,th,sg)
def main():
 i=os.environ.get("MAKEFUN_INPUT_DIR","/input");o=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(o,exist_ok=True)
 for f in sorted(x for x in os.listdir(i) if x.endswith(".in")):
  d=json.load(open(os.path.join(i,f)));t=[float(x) for x in d["timestamps"]];v=[float(x) for x in d["values"]]
  lb,on=K(t,v)
  if lb in (R1,R2,R3):
   on=t[0] if on is None else min(max(on,t[0]),t[-1])
  else:on=None
  json.dump({"label":lb,"onset_time":on},open(os.path.join(o,f[:-3]+".out"),"w"),separators=(",",":"))
main()
