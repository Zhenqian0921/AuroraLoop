function s=M08(dt)
% 两段集总热容。0–300 s 75%负荷，300 s 满载，900 s 降速，1500 s 恢复
if nargin<1, dt=1; end
assert(dt>0 && mod(300,dt)==0 && dt<=2)
s.time=(0:dt:2100)'; N=numel(s.time);
s.T=zeros(N,2); s.junction=zeros(N,1); s.energy=zeros(N-1,1);
a=M07(1,32*ones(1,8),6000); b=M07; c=M07(.6);
s.T(1,:)=[a.hot a.cold]; cap=20000; % J/K 每段
for i=1:N
    t=s.time(i);
    if t<300, p=a; Q=6000;
    elseif t>=900 && t<1500, p=c; Q=8000;
    else, p=b; Q=8000;
    end
    hot=s.T(i,1); cold=s.T(i,2);
    s.junction(i)=cold-p.cold+max(p.junction);
    if i==N, break; end
    rad=p.radiation*((hot+cold)/2+273.15)^4;
    transport=p.C*(hot-cold);
    s.T(i+1,:)=s.T(i,:)+dt/cap*[Q+p.pump-transport,transport-rad];
    s.energy(i)=cap*sum(s.T(i+1,:)-s.T(i,:))-dt*(Q+p.pump-rad);
end
end
