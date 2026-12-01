%% when users choose display (no matter amt or rmt) 
%% this script will show a bar responding to the muscle activity 

%% If the pulse has been delivered, remove the artifact after the pulse.
if trigger.active && (GetSecs - tms.trigger.time)*1000 <= emg.mep.off
    rms.trigger.index = find(rms.time >= tms.trigger.time,1,'first');
    [rms.filter,bar,target,display] = mt_display_bar(display.MVC, ...
        baseline.value,rms.data(rms.trigger.index-emg.filter.size+1:rms.trigger.index), ...
        win,wsize,display);
else
    [rms.filter,bar,target,display] = mt_display_bar(display.MVC, ...
        baseline.value,rms.data(end-emg.filter.size+1:end), ...
    win,wsize,display);
end

%% flip window
Screen('Flip',win);