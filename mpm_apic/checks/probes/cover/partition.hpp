// Select a hard assignment without ever coupling an occluded pair.
// Policy 1 takes a heaviest clique, then repeats on the uncovered intervals.
// Policy 2 inserts contributors, heaviest first, into the first feasible clique.
#if POLICY == 1
   for(int a:visList)visLinks[a].group=-1;
   int count=0;
   for(;;){
    double best=0,key=0;
    for(int a:visList){
     auto &u=visLinks[a];if(u.group>=0)continue;
     double sum=0;
     for(int b:visList){
      auto &v=visLinks[b];
      if(v.group<0 && v.lo<=u.hi && u.hi<=v.hi)sum+=w[v.row].w;
     }
     if(sum>best){best=sum;key=u.hi;}
    }
    if(best==0)break;
    for(int a:visList){
     auto &u=visLinks[a];
     if(u.group<0 && u.lo<=key && key<=u.hi)u.group=count;
    }
    count++;
   }
#elif POLICY == 2
   vector<int> seq(visList);
   stable_sort(seq.begin(),seq.end(),[&](int a,int b){return w[visLinks[a].row].w>w[visLinks[b].row].w;});
   vector<pair<double,double>> common;
   for(int a:seq){
    auto &u=visLinks[a];
    int k=0;
    while(k<int(common.size())&&(common[k].first>u.hi||common[k].second<u.lo))k++;
    if(k==int(common.size()))common.emplace_back(amin,amax);
    u.group=k;
    common[k].first=max(common[k].first,u.lo);
    common[k].second=min(common[k].second,u.hi);
   }
   int count=int(common.size());
#elif POLICY == 3 || POLICY == 4
   // One-sided sweep, no choice between equivalent covers.
   for(int a:visList)visLinks[a].group=-1;
   int count=0;
   constexpr bool reverse=POLICY==4;
   for(;;){
    double key=reverse?amin:amax;bool any=false;
    for(int a:visList){auto &u=visLinks[a];if(u.group>=0)continue;
     any=true;key=reverse?max(key,u.lo):min(key,u.hi);}
    if(!any)break;
    for(int a:visList){auto &u=visLinks[a];if(u.group<0 && u.lo<=key && key<=u.hi)u.group=count;}
    count++;
   }
#else
#error unknown partition policy
#endif
   if(count<2)throw runtime_error("missing split");
   for(int a:visList)if(visLinks[a].group<0||visLinks[a].group>=count)throw runtime_error("missing contributor");
