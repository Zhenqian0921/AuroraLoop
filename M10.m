function s=M10(n,N)
% 直矩形流道 1 x 3 x 100 mm，充分发展速度 + 3D 热发展。
% 以横截面 Poisson 求轴向速度，再沿轴向隐式推进能量方程。
if nargin<1, n=10; end
if nargin<2, N=100; end
assert(n>=3 && N>=2)
m=3*n; d=.001/n; dz=.1/N; k=.6; mu=.001;
L=kron(speye(m),lineK(n))+kron(lineK(m),speye(n));
% 每格接触的壁面个数，角点有两个面；无滑移为半格 Dirichlet
faces=zeros(n,m); faces([1 end],:)=1;
faces(:,[1 end])=faces(:,[1 end])+1;
f=faces(:); B=L+2*spdiags(f,0,n*m,n*m);
v=B\ones(n*m,1);
q=2/60000/40; scale=q/(sum(v)*d^2);
u=scale*v;
s.velocity=reshape(u,n,m); s.dp=mu*scale*.1/d^2;
s.flowError=sum(u)*d^2/q-1;
% 单流道 25 W，四壁均匀热流，忽略轴向导热与黏性耗散
flux=25/(.008*.1);
C=1000*4200*u*d^2;
D=decomposition(spdiags(C,0,n*m,n*m)+k*dz*L);
T=40*ones(n*m,1); s.field=zeros(n,m,N);
s.bulk=zeros(N+1,1); s.bulk(1)=40; s.wall=zeros(N,1);
for j=1:N
    T=D\(C.*T+flux*f*d*dz);
    s.field(:,:,j)=reshape(T,n,m);
    s.bulk(j+1)=C'*T/sum(C);
    s.wall(j)=f'*T/sum(f)+flux*d/(2*k);
end
s.z=(1:N)'*dz;
s.balance=(s.bulk(end)-40)*sum(C)-25;
ref=M04(2,1000,N);
s.bulkError=max(abs(s.bulk-ref.T'));
s.Nu=flux*.0015./(k*(s.wall-s.bulk(2:end)));
% 与 M05 采用的 Nu=4 换热闭合对照；同一四壁热流边界
s.reduced=ref.T(2:end)'+flux*.0015/(4*k);
s.wallError=s.reduced-s.wall;
end
