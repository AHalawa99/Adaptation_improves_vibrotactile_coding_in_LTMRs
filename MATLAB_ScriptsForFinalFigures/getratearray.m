%Get the rate array

%The rate array is F x A x (30 * 10) x %N
%N is the number of neurons.
%Each entry is the firing rate of that neuron, at that trial, during 
%that 100ms period. This is done for the entire recording sesssions (30s). 

%Only use the 12x3, and the neurons used for the ISI stuff. 
%Next step: hunt that down

% If a trial is missing for a neuron, then put -1. This is only the case 
% if the trigger is NaN

% If the trigger is a number, but the getspikes returns an empty array, 
% then that means the neuron fired 0 and thus the rate is 0. 
clear
NUM2 = false; %CHANGE ME IF YOU WANT
NUM3 = false;
NUM4 = false;

if NUM3 || NUM4
    frequencies = [10,20,30,40,50,70,100,120,160,200]; %#ok<UNRCH>
else
    frequencies = [10,20,30,40,50,70,100,120,160,200,250,300]; %#ok<UNRCH>
end
amplitudes = [1,1.5,2,2.5,3,3.5,4,4.5];
F = length(frequencies);
A = length(amplitudes);

%load neurons
load('Data/neurons.mat')
if NUM2
    neurons([4 5 7 8 12 15 20 21 23 24 26]) = []; %#ok<UNRCH>
elseif NUM3
    neurons([2 4 5 7 8 12 15 17 18 19 20 21 22 23 24 26]) = []; %#ok<UNRCH>
elseif NUM4
    neurons([2 4 5 6 7 8 9 12 15 17 18 19 20 21 22 23 24 26]) = []; %#ok<UNRCH>
end
N = length(neurons);

rates = zeros(F, A, 30*10, N);

for n = 1:N
    Neur = neurons(n);
    for freq = frequencies
        f = find(frequencies==freq);
        for amp = amplitudes
            a = find(amplitudes==amp);

            try
                [~,~] = Neur.getindices(freq,amp); %This will throw error if trail not done!
                for s = 1:30
                    spikes = Neur.getspikesthatsecond(freq, amp, s);
                    spikes = spikes - (s-1);

                    indexlst_end = s*10;
                    indexlst_start = indexlst_end - 9;
                    indexlst = indexlst_start:indexlst_end;

                    for intervalindx = 1:10
                        intervalend = intervalindx * 0.1;
                        intervalstart = intervalend - 0.1;
                        mask = (intervalstart < spikes) & (spikes < intervalend);
                        spikes_now = spikes(mask);

                        index = indexlst(intervalindx);
                        rates(f,a,index,n) = length(spikes_now)*10;
                    end
                end

            catch
                rates(f,a,:,n) = ones(1,1,30*10,1) .* -1;
            end
        end
    end
end