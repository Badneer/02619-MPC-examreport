%% Problem 6.4 - Linear and nonlinear plants with the same linear KFs
% Place beside Run61.m, Run62.m and Run63.m. Run those scripts first.
% Nominal pumps in both experiments. All level signals are deviations [cm].
clear; clc; close all;
folder = fileparts(mfilename('fullpath'));
for name = {'Models61.mat','Results62.mat','Results63.mat'}
    assert(isfile(fullfile(folder,name{1})), ...
        'Missing %s. Run Run61, Run62 and Run63 in order.',name{1});
end
m = load(fullfile(folder,'Models61.mat'));
r = load(fullfile(folder,'Results62.mat'));
s = load(fullfile(folder,'Results63.mat'));
t = r.t(:).'; Ts = m.Ts;
assert(isequal(t,s.t(:).') && all(abs(diff(t)-Ts)<1e-10));
R = m.Rdiscrete; xs = m.xis(:); ms = xs(1:4);
[A5,~,C5,~] = ssdata(m.sysSDE_d);
[A4,~,C4,~] = ssdata(m.sysIdentified_d);
E = [m.sysPC_d.B(:,3:4); zeros(2)];
Q5 = (m.QdSDE+m.QdSDE')/2;
P5 = diag([400 400 400 400 25 25]);
M = pinv(C4);
Q4 = 0.05^2*(M*M'); P4 = 0.10^2*(M*M');
assert(norm(Q4-r.Qid,'fro')<1e-9*max(1,norm(Q4,'fro')), ...
    'Inconsistent identified realization. Regenerate Results62.mat.');

%% Recover the full linear trajectory with the held step from Run63
% Both scripts use the same seed and OU increments. The step drives masses
% only. Its value is used to generate truth, never supplied to a filter.
offset = s.stepAmplitude(:)*double(t>=s.tStep);
Xstep = r.X;
shift = zeros(6,1);
for k = 1:numel(t)-1
    shift = A5*shift + E*offset(:,k);
    Xstep(:,k+1) = r.X(:,k+1)+shift;
end
assert(max(abs(C5*Xstep-s.Ztrue),[],'all')<1e-8 && ...
    max(abs(xs(5:6)+Xstep(5:6,:)+offset-s.Ftrue),[],'all')<1e-8, ...
    'The saved runs do not share the expected process noise. Rerun 61-63.');

%% Filter settings from Run62 and Run63
base4 = {A4,C4,Q4,P4};
base5 = {A5,C5,Q5,P5};
aug4 = {blkdiag(A4,eye(2)),[C4 eye(2)], ...
    blkdiag(Q4,s.sigmaLevelBias^2*eye(2)),blkdiag(P4,0.10^2*eye(2))};
aug5 = {[A5 E; zeros(2,6) eye(2)],[C5 zeros(2)], ...
    blkdiag(Q5,s.sigmaFlowBias^2*eye(2)),blkdiag(P5,25*eye(2))};
names = {'P4 base dynamic','P4 base static','P5 base dynamic','P5 base static', ...
    'P4 augmented dynamic','P4 augmented static','P5 augmented dynamic','P5 augmented static'};
models = {base4,base5,aug4,aug5};
cases = {'No step','Step'};
last = t>=t(end)-300;
rows = cell(12,2); values = zeros(12,8); row = 0;
for c = 1:2
    if c == 1
        X = r.X; Z = r.Ztrue; Y = r.Y;
        ref = {r.ZdynId,r.ZstatId,r.Zdyn,r.Zstat};
    else
        X = Xstep; Z = s.Ztrue; Y = s.Y;
        ref = {s.Z4baseDyn,s.Z4baseStat,s.Z5baseDyn,s.Z5baseStat, ...
               s.Z4dyn,s.Z4stat,s.Z5dyn,s.Z5stat};
    end
    % Use identical sampled sensor noise in the two plants.
    Znl = nonlinearLevels(X(1:4,:),ms,Ts);
    Ynl = Znl+(Y-Z);
    out(c).scenario = cases{c};
    out(c).Zlinear = Z; out(c).Znonlinear = Znl;
    out(c).Ylinear = Y; out(c).Ynonlinear = Ynl;
    out(c).methods = names(1:numel(ref));
    for j = 1:numel(ref)/2
        [dyn,stat] = filterPair(models{j},R,[Y;Ynl]);
        pair = {dyn,stat};
        for p = 1:2
            i = 2*j-2+p; H = pair{p};
            assert(max(abs(H(1:2,:)-ref{i}),[],'all')<1e-6, ...
                'Linear check failed for %s. Regenerate all MAT files.',names{i});
            err = H-[Z;Znl];
            row = row+1;
            rows(row,:) = {cases{c},names{i}};
            values(row,:) = [sqrt(mean(err.^2,2)).' mean(err(:,last),2).'];
            out(c).linear(:,:,i) = H(1:2,:);
            out(c).nonlinear(:,:,i) = H(3:4,:);
        end
    end
end
cols = {'Lin1','Lin2','Nonlin1','Nonlin2'};
rmse64 = [cell2table(rows,'VariableNames',{'Scenario','Filter'}) ...
    array2table(values(:,1:4),'VariableNames',cols)];
meanError64 = [rmse64(:,1:2) array2table(values(:,5:8),'VariableNames',cols)];
disp('Full-run level RMSE [cm]'); disp(rmse64);
disp('Signed mean error, final five minutes [cm]'); disp(meanError64);
save(fullfile(folder,'Results64.mat'),'t','out','rmse64','meanError64');
writetable(rmse64,fullfile(folder,'RMSE64.csv'));
writetable(meanError64,fullfile(folder,'MeanError64.csv'));

%% Compare errors for the augmented dynamic filters after introducing the step
figure('Color','w','Name','Problem 6.4');
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for i = [5 7]
    for tank = 1:2
        nexttile;
        plot(t/60,out(2).linear(tank,:,i)-out(2).Zlinear(tank,:),'k-'); hold on;
        plot(t/60,out(2).nonlinear(tank,:,i)-out(2).Znonlinear(tank,:),'r--');
        xline(s.tStep/60,':','HandleVisibility','off'); grid on;
        title(sprintf('%s, Tank %d',names{i},tank));
        xlabel('Time [min]'); ylabel('Error [cm]');
        legend('Linear plant','Nonlinear plant','Location','best');
    end
end
exportgraphics(gcf,fullfile(folder,'64_level_errors.png'),'Resolution',300);

%% Local functions
function Z = nonlinearLevels(X,ms,Ts)
    % Integrate the difference between the two tank mass balances.
    % Pump and disturbance terms cancel because both plants share them.
    % X is the saved linear mass deviation, interpolated linearly between
    % samples. The intersample OU path was not saved, so this is approximate.
    area = 380.1327; rho = 1; g = 981; a = 1.2272;
    q0 = a*sqrt(2*g*ms/(rho*area));
    assert(norm(q0-[290;350;110;140],inf)<1e-5,'Check the Run51 parameters.');
    D = rho*[-1 0 1 0;0 -1 0 1;0 0 -1 0;0 0 0 -1];
    % q(ms+X+e) minus the linearized outlet q0 + q0.*X./(2*ms)
    f = @(x,e) D*(q0.*(sqrt(1+(x+e)./ms)-1-x./(2*ms)));
    e = zeros(size(X));
    for k = 1:size(X,2)-1
        x = X(:,k); y = X(:,k+1); mid = (x+y)/2; v = e(:,k);
        k1 = f(x,v);
        k2 = f(mid,v+Ts*k1/2);
        k3 = f(mid,v+Ts*k2/2);
        k4 = f(y,v+Ts*k3);
        e(:,k+1) = v+Ts*(k1+2*k2+2*k3+k4)/6;
    end
    assert(isreal(e) && all(isfinite(e(:))) && all(ms+X+e>0,'all'));
    Z = (X(1:2,:)+e(1:2,:))/(rho*area);
end

function [dyn,stat] = filterPair(model,R,Y)
    % Two columns of state estimates, one per plant. Same gains for both.
    [A,C,Q,P] = model{:};
    S = dare(A',C',Q,R); Ks = (S*C')/(C*S*C'+R);
    I = eye(size(A)); xd = zeros(size(A,1),2); xs = xd;
    dyn = zeros(size(Y)); stat = dyn;
    for k = 1:size(Y,2)
        y = reshape(Y(:,k),2,2);
        K = (P*C')/(C*P*C'+R);
        xd = xd+K*(y-C*xd); xs = xs+Ks*(y-C*xs);
        dyn(:,k) = reshape(C*xd,4,1); stat(:,k) = reshape(C*xs,4,1);
        xd = A*xd; xs = A*xs; % zero pump deviations
        L = I-K*C;
        P = A*(L*P*L'+K*R*K')*A'+Q;
        P = (P+P')/2;
    end
end
