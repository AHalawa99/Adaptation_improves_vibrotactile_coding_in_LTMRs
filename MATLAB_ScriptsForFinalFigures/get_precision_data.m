clear

load('Data/neurons.mat')
frequencies = [10;20;30;40;50;70;100;120;160;200;250;300];
amplitudes = [3;3.5;4;4.5];
F = length(frequencies);
A = length(amplitudes);

normTDs = zeros(F,A,30,length(neurons));
TDs = zeros(F,A,30,length(neurons));
Rs = zeros(F,A,30,length(neurons));
plotflag = false;

for i = 1:length(neurons)
    n = neurons(i);
    for s = 1:30
        interval = [s-1 s];
        for f = 1:F
            freq = frequencies(f);
            for a = 1:A
                amp = amplitudes(a);
                try
                    [~,TD,Rdirec,normTD] = n.getprecision2(freq,amp,interval,plotflag);
                    TDs(f,a,s,i) = TD;
                    Rs(f,a,s,i) = Rdirec;
                    normTDs(f,a,s,i) = normTD;
                catch
                    TDs(f,a,s,i) = NaN;
                    Rs(f,a,s,i) = NaN;
                    normTDs(f,a,s,i) = NaN;
                end
            end
        end
    end
end


save('ALL_precision_data.mat')