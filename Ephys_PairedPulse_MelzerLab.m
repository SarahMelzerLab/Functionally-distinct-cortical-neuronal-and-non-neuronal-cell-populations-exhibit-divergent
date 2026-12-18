%code written by the MelzerLab and published in Heimbach et al 2026

%%variables
close all
clear
pulse1=5001;%adjust!! number of milliseconds*10 + 1
pulse2=5501;%adjust!!! number of milliseconds*10 + 1
Rstime=20550;
display=input('type 1 if first 1% got cut off. type 0 if normal!')
if display==1
    pulse1=5001-216;%adjust!! number of milliseconds + 1
pulse2=5501-216;%adjust!!! number of milliseconds + 1
Rstime=20510-216;
end
Experiment=1;
totalNumSweeps=10;
washin=input('type 1 if washin experiment, type 0 if one timepoint only')
peakDuration=70;

%% define folder
[filename,directory]=uigetfile;%select recording to be analyzed
cd(directory)
load(filename);

%% load traces
startrecording=input('What is the number of the first series recorded for this experiment?');%79;
if washin==1
    %washinstart=input('Trace number for peptide application')
    disp(strcat('assuming 3 min baseline: ',string(startrecording+18)))
    washinstart=startrecording+18;
    washinstart=washinstart-startrecording+1;
end
if washin==1
    endrecording=input('what is the last series?')
else
    %endrecording=startrecording;
     endrecording=input('what is the last series?')
end
j=0;
X=[];
for k=startrecording:endrecording;
ME=0;
    for i=1:totalNumSweeps
        try
            t=eval(strcat('Trace_',num2str(Experiment),'_',num2str(k),'_',num2str(i),'_1'));
        catch ME
            
        end
        if ME==0
            t=eval(strcat('Trace_',num2str(Experiment),'_',num2str(k),'_',num2str(i),'_1'));
            t=t(:,2);
            j=j+1;
            X(:,j)=t;
        else
            disp('Warning: number of sweeps is smaller:')
            disp(i-1)
            break
        end
    end
end

%% calculate series resistance of every trace

close all
fill([Rstime,Rstime+46,Rstime+46,Rstime],[1 1 -8*10^-9 -8*10^-9],'g','EdgeAlpha',0,'FaceAlpha',0.3)
hold on 
plot(X)
axis([20520 20630 -3*10^-9 1*10^-9])
pause(0.5)
Rstimeok=input('Rs calculation period ok? 0 if yes, enter value where Rs calculation starts if not.')
if Rstimeok==0
else
    Rstime=Rstimeok
end

Rs=((zeros(1,length(X(1,:)))-0.010)./(min(X(Rstime:Rstime+46,:))-median(X(Rstime-50:Rstime,:))))/1000000;%series resistance in Ohm: -10mV/amplitude
% figure; plot(Rs,'k-');hold on
% plot([0,length(X(1,:))],[Rs(1)*0.8,Rs(1)*0.8],'r-')
% plot([0,length(X(1,:))],[Rs(1)*1.2,Rs(1)*1.2],'g-')
% pause(1)
% Rscheck=input('cut recording bc of too much Rs change? indicate at which number to cut or use 0 for no cutting')
% if Rscheck==0
     Rscheck=length(Rs)
% end
%% calculate amplitudes of every trace
R=[];
for i=1:Rscheck
    R(:,i)=median([X(1:length(X)-2,i),X(2:length(X)-1,i),X(3:end,i)]')'; % calculate a sliding window, but using the median to get rid of noise
end
close all
hold on
fill([pulse1,pulse1+peakDuration,pulse1+peakDuration,pulse1],[1 1 -8*10^-9 -8*10^-9],'g','EdgeAlpha',0,'FaceAlpha',0.3)
fill([pulse2,pulse2+peakDuration,pulse2+peakDuration,pulse2],[1 1 -8*10^-9 -8*10^-9],'g','EdgeAlpha',0,'FaceAlpha',0.3)
plot(R)
axis([4960 5140 -3*10^-9 1*10^-9])
pause(0.5)

peakDurationok=input('type 0 if ok, type where AMP1 peak calculation should end if not')
if peakDurationok==0
else
    peakDuration=peakDurationok-pulse1
end

Amp1=(min(R(pulse1:pulse1+peakDuration,:))-median(X(pulse1-100:pulse1,:)));%amplitude in Amp
Amp2=(min(R(pulse2:pulse2+peakDuration,:))-median(X(pulse1-100:pulse1,:)));%amplitude in Amp
figure
plot(X(:,1)); hold on
plot(5001,((min(X(pulse1:pulse1+peakDuration,1)))),'*r')
plot(5501,((min(X(pulse2:pulse2+peakDuration,1)))),'*g')


%% calculate Paired pulse ratio
PPR=movmean(Amp2,6)./movmean(Amp1,6); %calculate based on 1 min long sliding window, otherwise the PPR when second Amp is close to 0 is blowing up those times superlinearly
PPR2=mean(Amp2)/mean(Amp1);


%% calculate mean response
meanresponse=mean(X(4500:6000,:)');

%% save image with first sweep, sweep with first AP and sweep with max freq
close all
figure('Position',[100 100 700 700],'Color',[1 1 1])
subplot(3,3,6,'XTickLabel',[5:5:j],'XTick',[5:5:j]);hold on;title('Rs')
plot(Rs(1:Rscheck),'k-');hold on
plot([0,Rscheck],[mean(Rs(1:24))*0.75,mean(Rs(1:24))*0.75],'r-')
plot([0,Rscheck],[mean(Rs(1:24))*1.25,mean(Rs(1:24))*1.25],'g-') %for 25% deviation (change to 0.8 and 1.2 for 20%)

if washin==1
plot([washinstart,Rscheck],[min(Rs)*0.8-1 min(Rs)*0.8-1],'g-','LineWidth',2)
%plot([(15*11)+1 Rscheck],[min(Rs)*0.8-1 min(Rs)*0.8-1],'b-','LineWidth',2)
end
xlabel('sweep No')
ylabel('Series resistance [MOhm]')
axis([0 Rscheck (round(min(Rs)*0.8)-2) (round(max(Rs)*1.2)+2)])

subplot(3,3,1,'XTickLabel',[15:15:j],'XTick',[15:15:j]);hold on;title('Amplitudes')
plot(Amp1(1:Rscheck)*1000000000000,':','Color',[0.7 0.7 0.7],'LineWidth',0.5)
plot(Amp2(1:Rscheck)*1000000000000,'r:','LineWidth',0.5)
plot(movmean(Amp1(1:Rscheck)*1000000000000,18),'k-','LineWidth',2)
plot(movmean(Amp2(1:Rscheck)*1000000000000,18),'r-','LineWidth',2)
if washin==1
plot([washinstart,washinstart+19],[min(Amp1(1:Rscheck))*1000000000000 min(Amp1(1:Rscheck))*1000000000000],'g-','LineWidth',2)
%plot([(15*11)+1 Rscheck],[min(Amp1(1:Rscheck))*1000000000000 min(Amp1(1:Rscheck))*1000000000000],'b-','LineWidth',2)
end
text(length(Rs),mean(Amp1)*1000000000000,'Amp1','Color','k')
text(length(Rs),mean(Amp2)*1000000000000,'Amp2','Color','r')
xlabel('sweep No')
ylabel('pA')

subplot(3,3,2,'XTickLabel',[15:15:j],'XTick',[15:15:j]);hold on;title('paired pulse ratio')
plot(PPR(1:Rscheck),'-','Color',[0.7 0.7 0.7],'LineWidth',1)
plot(movmean(PPR(1:Rscheck),18),'b-','LineWidth',2)
if washin==1
plot([washinstart,washinstart+19],[min(PPR)-0.01 min(PPR)-0.01],'g-','LineWidth',2)
%plot([(15*11)+1 Rscheck],[min(PPR)-0.01 min(PPR)-0.01],'b-','LineWidth',2)
end
plot([1 length(Rs)],[mean(PPR) mean(PPR)],'m:','LineWidth',2)
plot([1 length(Rs)],[PPR2 PPR2],'c:','LineWidth',2)
text(length(Rs),PPR2+0.05,'PPR','Color','m')
text(length(Rs),PPR2,'PPR2','Color','c')
xlabel('sweep No')
ylabel('ration Amp2/Amp1')

subplot(3,3,5,'XTickLabel',[1:5],'XTick',[10000:10000:50000]);hold on;title('raw data')
xlabel('time [sec]'); ylabel('pA')
plot(X(:,1:Rscheck)*1000000000000)
axis([0 22000 min(X(:))*1000000000000 max(X(:))*1000000000000])

subplot(3,3,4,'XTickLabel',[50:50:100],'XTick',[500:500:1000]);hold on;title('mean response')
xlabel('time [msec]'); ylabel('pA')
plot(X(4500:6000,:)*1000000000000,':','Color',[0.6 0.6 0.6])
if display==1
    plot([501-216 501-216], [-1000 1000],':g','LineWidth',2)
    plot([1001-216 1001-216], [-1000 1000],':g','LineWidth',2)
else
plot([501 501], [-1000 1000],':g','LineWidth',2)
plot([1001 1001], [-1000 1000],':g','LineWidth',2)
end
plot(meanresponse*1000000000000,'-k','LineWidth',2)
axis([1 1500 (min(min(X(5000:6000,:)))*1000000000000) max(max(X(5000:6000,:)))*1000000000000])

if washin==1
subplot(3,3,7,'XTickLabel',[50:50:100],'XTick',[500:500:1000]);hold on;title('baseline')
xlabel('time [msec]'); ylabel('pA')
if display==1
    plot([501-216 501-216], [-1000 1000],':g','LineWidth',2)
    plot([1001-216 1001-216], [-1000 1000],':g','LineWidth',2)
else
plot([5001 5001], [-1000 1000],':g','LineWidth',2)
plot([5501 5501], [-1000 1000],':g','LineWidth',2)
end
plot(mean(X(:,1:18)')*1000000000000,'k-')%3 min baseline
axis([4500 6000 (min(min(X(5000:6000,:)))*1000000000000) max(max(X(5000:6000,:)))*1000000000000])

subplot(3,3,8,'XTickLabel',[50:50:100],'XTick',[500:500:1000]);hold on;title('wash-in')
xlabel('time [msec]'); ylabel('pA')
if display==1
    plot([501-216 501-216], [-1000 1000],':g','LineWidth',2)
    plot([1001-216 1001-216], [-1000 1000],':g','LineWidth',2)
else
plot([5001 5001], [-1000 1000],':g','LineWidth',2)
plot([5501 5501], [-1000 1000],':g','LineWidth',2)
end
plot(mean(X(:,33:44)')*1000000000000,'k-')%minutes 4-8
axis([4500 6000 (min(min(X(5000:6000,:)))*1000000000000) max(max(X(5000:6000,:)))*1000000000000])

subplot(3,3,9,'XTickLabel',[50:50:100],'XTick',[500:500:1000]);hold on;title('wash-out')
xlabel('time [msec]'); ylabel('pA')
if display==1
    plot([501-216 501-216], [-1000 1000],':g','LineWidth',2)
    plot([1001-216 1001-216], [-1000 1000],':g','LineWidth',2)
else
plot([5001 5001], [-1000 1000],':g','LineWidth',2)
plot([5501 5501], [-1000 1000],':g','LineWidth',2)
end
plot(mean(X(:,50:end)')*1000000000000,'k-')%minutes 9 to 11
axis([4500 6000 (min(min(X(5000:6000,:)))*1000000000000) max(max(X(5000:6000,:)))*1000000000000])
    subplot(3,3,3) 
    hold on
    plot(Amp1(1:18),Amp2(1:18),'k.')
    plot(Amp1(24:41),Amp2(24:41),'r.')
end

%% save variables and image
saveas(gcf,strcat(filename(1:length(filename)-4),'_',num2str(startrecording),'_analysis'),'png')
saveas(gcf,strcat(filename(1:length(filename)-4),'_',num2str(startrecording),'_analysis'),'png')
print('-depsc','-painters',strcat(filename(1:length(filename)-4),'_',num2str(startrecording),'_analysis'));
save(strcat(filename(1:length(filename)-4),'_',num2str(startrecording),'_analysis'),'filename','directory','j','Rs','Amp1','Amp2','PPR','PPR2','Rscheck','startrecording','X','Rstime','pulse1','pulse2','peakDuration','meanresponse');
