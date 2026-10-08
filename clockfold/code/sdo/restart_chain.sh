#!/bin/bash
# stop the orphaned reducer BY PID (children first), then start the new chain
kill $(ps -o pid= --ppid 1710055) 2>/dev/null; kill 1710055 2>/dev/null; sleep 2
ps -o pid= -p 1710055 && echo "reducer still alive" || echo "reducer stopped"
rm -f ~/sdo/red171_2014.npz
cd ~/sdo && (nohup setsid ./fold_chain.sh > /dev/null 2>&1 < /dev/null &)
sleep 2; ps -eo pid,etime,args | grep "[f]old_chain.sh" | cut -c1-80
