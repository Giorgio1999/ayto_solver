#include <vector>
#include <iostream>
#include <cmath>
#include <string>
#include <fstream>
#include <iomanip>
#include <random>
#include <regex>

using vecD = std::vector<double>;
using vecDs = std::vector<vecD>;
using night = std::pair<vecD,double>;
using vecV = std::vector<night>;
using str = std::string;
using vecS = std::vector<str>;

double scalar(const vecD &a,const vecD &b);
vecV makeNorm(const size_t &N);
vecV makeNorm(const size_t&N1,const size_t&N2);
double round(const double&a,const double&digits);
vecD zero(const size_t&N);
vecD zero(const size_t&N1,const size_t&N2);
void Print(const vecV&x,const size_t&N);
void Print(const vecV&x,const size_t&N1,const size_t&N2);
void Print(const vecV&x,const size_t&N,const vecS&names1,const vecS&names2);
void Print(const vecV&x,const size_t&N1,const size_t&N2,const vecS&names1,const vecS&names2);
void Print(const vecD&x,const size_t&N);
void Print(const vecD&x,const size_t&N,const vecS&names1,const vecS&names2);
void Print(const vecD&x,const size_t&N1,const size_t&N2,const vecS&names1,const vecS&names2);
double sigmoid(const double&x);
double dsigmoid(const double&x);
double desmooth(const double&x);
vecD solve(const vecV&data,const size_t&N);
vecD solve(const vecV&data,const size_t&N1,const size_t&N2);
vecV ReadCSV( str path,const vecV&norm,const size_t&N);
vecV ReadAYTO(str path,size_t&N1,size_t&N2,vecS&names1,vecS&names2);
void mainCSV(str path);
void mainAYTO(str path);
void mainSelf();
double dev(const vecD&x,const size_t&N);
vecD correlation(const vecD&x);
vecD sample(const vecD&x,const size_t&N,const vecV&data);
vecD sample(const vecD&x,const size_t&N1,const size_t&N2,const vecV&data);
vecD sampleMB(const vecD&x,const size_t&N,const vecV&data);
vecD sampleMB(const vecD&x,const size_t&N1,const size_t&N2,const vecV&data);
size_t findNames(const vecS&pair,const vecS&names1,const vecS&names2,const size_t&N);
int findNames(const vecS&pair,const vecS&names1,const vecS&names2,const size_t&N1,const size_t&N2);


int main(int argc,char* argv[]){
    if(argc > 1){
        str path = argv[1];
        std::cout << "Reading from: \"" << path << "\"" << std::endl;
        std::regex type_detector("[.](\\w*)");
        std::smatch m;
        if(std::regex_search(path,m,type_detector)){
            if(m[1].str()=="csv"){
                mainCSV(path);
            }
            else if(m[1].str()=="ayto"){
                mainAYTO(path);
            }
            else{
                std::cout << "Unkown extension: \"" << m[1].str() << "\"" << std::endl;
            }
        }
        else if(path == "play_self"){
            mainSelf();
        }

    }
    else{
        std::cout << "Ayto solver by Giorgio. Usage: ayto_solver [filename].[csv/ayto]" << std::endl;
    }
}

double scalar(const vecD & a,const vecD& b){
    size_t N = a.size();
    double res = 0;
    for(size_t i=0;i<N;i++){
        res += a[i]*b[i];
    }
    return res;
}

vecV makeNorm(const size_t&N){
    vecV res;
    vecD dum;
    dum.resize(N*N);
    for(size_t stride=0;stride<N;stride++){
        for(size_t mu=0;mu<N*N;mu++){
            dum[mu] = 0;
        }
        for(size_t mu=0;mu<N;mu++){
            dum[mu+stride*N] = 1;
        }
        res.push_back(night(dum,1));
    }
    for(size_t stride=0;stride<N;stride++){
        for(size_t mu=0;mu<N*N;mu++){
            dum[mu] = 0;
        }
        for(size_t mu=0;mu<N;mu++){
            dum[stride+mu*N] = 1;
        }
        res.push_back(night(dum,1));
    }
    return res;
}

vecV makeNorm(const size_t&N1,const size_t&N2){
    vecV res;
    vecD dum = zero(N1,N2);
    for(size_t stride=0;stride<N1;stride++){
        dum = zero(N1,N2);
        for(size_t mu=0;mu<N1;mu++){
            dum[mu+stride*N2] = 1;
        }
        res.push_back(night(dum,1));
    }
    for(size_t stride=0;stride<N2;stride++){
        dum = zero(N1,N2);
        for(size_t mu=0;mu<N2;mu++){
            dum[stride+mu*N2] = 1;
        }
        res.push_back(night(dum,1));
    }
    return res;
}

double round(const double&a,const double&digits){
    return std::round(a*std::pow(10,digits))/std::pow(10,digits);
}

vecD zero(const size_t&N){
    vecD res;
    for(size_t mu=0;mu<N*N;mu++){
        res.push_back(0);
    }
    return res;
}

vecD zero(const size_t&N1,const size_t&N2){
    vecD res;
    for(size_t mu=0;mu<N1*N2;mu++){
        res.push_back(0);
    }
    return res;
}

void Print(const vecV&x,const size_t&N){
    std::cout << std::setprecision(2) << std::fixed;
    size_t M = x.size();
    for(size_t i=0;i<M;i++){
        for(size_t mu=0;mu<N*N;mu++){
            std::cout << x[i].first[mu] << ", ";
            if((mu+1)%N==0){
                std::cout << std::endl;
            }
        }
        std::cout << std::endl;
    }
}

void Print(const vecV&x,const size_t&N1,const size_t&N2){
    std::cout << std::setprecision(2) << std::fixed;
    size_t M = x.size();
    for(size_t i=0;i<M;i++){
        for(size_t mu=0;mu<N1*N2;mu++){
            std::cout << x[i].first[mu] << ", ";
            if((mu+1)%N2==0){
                std::cout << std::endl;
            }
        }
        std::cout << std::endl;
    }
}

void Print(const vecV&x,const size_t&N,const vecS&names1,const vecS&names2){
    std::cout << std::setprecision(2) << std::fixed;
    size_t M = x.size();
    for(size_t i=0;i<M;i++){
        for(size_t mu=0;mu<N;mu++){
            std::cout << std::setw(10) << names1[mu] << ": ";
            for(size_t nu=0;nu<N;nu++){
                std::cout << x[i].first[mu+N*nu] << " " << names2[nu] << ", ";
            }
            std::cout << std::endl;
        }
        std::cout << std::endl;
    }
}

void Print(const vecV&x,const size_t&N1,const size_t&N2,const vecS&names1,const vecS&names2){
    std::cout << std::setprecision(2) << std::fixed;
    size_t M = x.size();
    for(size_t i=0;i<M;i++){
        Print(x[i].first,N1,N2,names1,names2);
        std::cout << std::endl;
    }
    std::cout << std::endl;
}

void Print(const vecD&x,const size_t&N){
    std::cout << std::setprecision(2) << std::fixed;
    size_t N2 = N*N;
    for(size_t mu=0;mu<N2;mu++){
        std::cout << round(x[mu],2) << ", ";
        if((mu+1)%N==0){
            std::cout << std::endl;
        }
    }
    std::cout << std::endl << "-----------------------" << std::endl;
}

void Print(const vecD&x,const size_t&N,const vecS&names1,const vecS&names2){
    std::cout << std::setprecision(2) << std::fixed;
    size_t N2 = N*N;
    for(size_t mu=0;mu<N;mu++){
        std::cout << std::setw(10) << names1[mu] << ": ";
        for(size_t nu=0;nu<N;nu++){
            std::cout << x[mu+N*nu] << " " << names2[nu] << ", ";
        }
        std::cout << std::endl;
    }
}

void Print(const vecD&x,const size_t&N1,const size_t&N2,const vecS&names1,const vecS&names2){
    std::cout << std::setprecision(2) << std::fixed;
    size_t NxN = N1*N2;
    for(size_t mu=0;mu<N1;mu++){
        std::cout << std::setw(10) << names1[mu] << ": ";
        for(size_t nu=0;nu<N2;nu++){
            std::cout << x[nu+N2*mu] << " " << names2[nu] << ", ";
        }
        std::cout << std::endl;
    }
}

double sigmoid(const double&x){
    double a=2;
    double b=-0.5;
    return 1./(1.+std::exp(-a*(x+b)));
}

double dsigmoid(const double&x){
    double a=10;
    double b=-0.5;
    return a*std::exp(a*(x+b))/std::pow(std::exp(a*(x+b))+1,2);
}

double desmooth(const double&x){
    if(x < 0){
        return 0;
    }
    if(x>1){
        return 1;
    }
    return x;
}

vecD solve(const vecV&data,const size_t&N){
    double eta = 0.05;
    vecD x = zero(N);
    size_t M = data.size();
    vecD delta;
    size_t N2 = N*N;
    delta.resize(N2);
    double errorCount = 0;
    std::cout << std::setprecision(2) << std::scientific;
    while(true){
        for(size_t mu=0;mu<N2;mu++){
            delta[mu] = 0;
            for(size_t i=0;i<M;i++){
                delta[mu] += data[i].first[mu]*(data[i].second-scalar(data[i].first,x));
            }
        }
        errorCount = 0;
        for(size_t mu=0;mu<N2;mu++){
            x[mu] += eta*delta[mu];
            errorCount += delta[mu]*delta[mu];
        }
        for(size_t mu=0;mu<N2;mu++){
            x[mu] = desmooth(x[mu]);
        }
        std::cout << errorCount << "\r";
        if(errorCount < 1e-15){
            std::cout << std::endl;
            break;
        }
    }
    return x;
}

vecD solve(const vecV&data,const size_t&N1,const size_t&N2){
    double eta = 0.05;
    vecD x = zero(N1,N2);
    size_t M = data.size();
    vecD delta = zero(N1,N2);
    size_t NxN = N1*N2;
    double errorCount = 0;
    std::cout << std::setprecision(2) << std::scientific;
    while(true){
        for(size_t mu=0;mu<NxN;mu++){
            delta[mu] = 0;
            for(size_t i=0;i<M;i++){
                delta[mu] += data[i].first[mu]*(data[i].second-scalar(data[i].first,x));
            }
        }
        errorCount = 0;
        for(size_t mu=0;mu<NxN;mu++){
            x[mu] += eta*delta[mu];
            errorCount += delta[mu]*delta[mu];
        }
        for(size_t mu=0;mu<NxN;mu++){
            x[mu] = desmooth(x[mu]);
        }
        std::cout << errorCount << "\r";
        if(errorCount < 1e-15){
            std::cout << std::endl;
            break;
        }
    }
    return x;
}

vecV ReadCSV(str path,const vecV&norm,const size_t&N){
    vecV data;
    for(night n:norm){
        data.push_back(n);
    }
    std::fstream in(path);
    str line = "";
    size_t mu = 0;
    size_t i = 0;
    vecD dum;
    double L;
    size_t N2 = N*N;
    while(std::getline(in,line)){
        for(char c :line){
            if(c==','){
                continue;
            }
            if(c=='0'){
                dum.push_back(0);
                mu++;
            }
            if(c=='1'){
                dum.push_back(1);
                mu++;
            }
            if(mu==N2){
                std::getline(in,line);
                L = std::stod(line);
                data.push_back(night(dum,L));
                dum.clear();
                L = 0;
                mu = 0;
                break;
            }
        }
    }
    in.close();
    return data;
}

vecV ReadAYTO(str path,size_t&N1,size_t&N2,vecS&names1,vecS&names2){
    vecV res;
    std::fstream in(path);
    str line = "";
    std::getline(in,line);
    if(line=="Players"){
        std::getline(in,line);
        std::regex comma_catcher(",");
        std::regex space_catcher(" ");
        std::regex x_catcher("x");
        vecS ns(std::sregex_token_iterator(line.begin(),line.end(),x_catcher,-1),std::sregex_token_iterator());
        N1 = std::stoi(ns[0]);
        N2 = std::stoi(ns[1]);
        res = makeNorm(N1,N2);
        std::cout << "N1 " << N1 << ", N2 " << N2 << std::endl;
        std::getline(in,line);
        names1 = vecS(std::sregex_token_iterator(line.begin(),line.end(),comma_catcher,-1),std::sregex_token_iterator());
        for(str name:names1){
            std::cout << name << ", ";
        }
        std::cout << std::endl;
        std::getline(in,line);
        names2 = vecS(std::sregex_token_iterator(line.begin(),line.end(),comma_catcher,-1),std::sregex_token_iterator());
        for(str name:names2){
            std::cout << name << ", ";
        }
        std::cout << std::endl;
        size_t mb_counter = 1;
        size_t mn_counter = 1;
        std::getline(in,line);
        while(std::getline(in,line)){
            if(line==("MatchBox "+std::to_string(mb_counter))){
                std::getline(in,line);
                vecS pair(std::sregex_token_iterator(line.begin(),line.end(),comma_catcher,-1),std::sregex_token_iterator());
                vecD matchbox = zero(N1,N2);
                int ind = findNames(pair,names1,names2,N1,N2);
                if(ind > -1){
                    matchbox[ind] = 1;
                }
                else{
                    std::cout << "error0.1" << std::endl;
                    throw "File not in correct format.";
                }
                std::getline(in,line);
                vecS lights(std::sregex_token_iterator(line.begin(),line.end(),space_catcher,-1),std::sregex_token_iterator());
                if(lights[0] == "Lights"){
                    res.push_back(night(matchbox,std::stod(lights[1])));
                }
                else{
                    std::cout << "error0" << std::endl;
                    throw "File not in correct format.";
                }
                mb_counter++;
            }
            if(line==("Night "+std::to_string(mn_counter))){
                vecD matchNight = zero(N1,N2);
                double sqrt = N1>N2?N1:N2;
                for(size_t i=0;i<4;i++){
                    std::getline(in,line);
                    vecS pair(std::sregex_token_iterator(line.begin(),line.end(),comma_catcher,-1),std::sregex_token_iterator());
                    int ind = findNames(pair,names1,names2,N1,N2);
                    if(ind > -1){
                        matchNight[ind] = 1;
                    }
                    else{
                        std::cout << "error1.1" << std::endl;
                        throw "File not in correct format.";
                    }
                }
                std::getline(in,line);
                vecS lights(std::sregex_token_iterator(line.begin(),line.end(),space_catcher,-1),std::sregex_token_iterator());
                if(lights[0] == "Lights"){
                    res.push_back(night(matchNight,std::stod(lights[1])));
                }
                else{
                    std::cout << "error1" << std::endl;
                    throw "File not in correct format.";
                }
                mn_counter++;
            }
        }
    }
    else{
        std::cout << "error2" << std::endl;
        throw "File not in correct format.";
    }
    in.close();
    return res;
}

double dev(const vecD&x,const size_t&N){
    size_t N2 = N*N;
    double res = 0;
    for(size_t mu=0;mu<N2;mu++){
        res += (1-x[mu])*(1-x[mu]);
    }
    return res/double(N2);
}

vecD correlation(const vecD&x){
    vecD res;
    size_t N2 = x.size();
    for(size_t mu=0;mu<N2;mu++){
        for(size_t nu=0;nu<N2;nu++){
            res.push_back(x[mu]*x[nu]);
        }
    }
    return res;
}

vecD sample(const vecD&x,const size_t&N,const vecV&data){
    vecD res;
    size_t N2 = N*N;
    res.resize(N2);
    std::random_device rd;
    std::mt19937 rng(rd());

    double error = 1e10;
    while(error > 0){
        res = zero(N);
        for(size_t mu=0;mu<N;mu++){
            std::discrete_distribution<int> dist(x.begin()+N*mu,x.begin()+N*(mu+1));
            res[dist(rng)+N*mu] = 1;
        }
        error = 0;
        for(night n:data){
            error += (n.second-scalar(n.first,res))*(n.second-scalar(n.first,res));
        }
    }

    return res;
}

vecD sample(const vecD&x,const size_t&N1,const size_t&N2,const vecV&data){
    vecD res = zero(N1,N2);
    size_t NxN = N1*N2;
    std::random_device rd;
    std::mt19937 rng(rd());
    
    double error = 1e10;
    if(N1>=N2){
        while(error > 0){
            res = zero(N1,N2);
            for(size_t mu=0;mu<N1;mu++){
                vecD row(x.begin()+N2*mu,x.begin()+N2*(mu+1));
                std::discrete_distribution<int> dist(row.begin(),row.end());
                res[dist(rng)+N2*mu] = 1;
            }
            error = 0;
            for(night n:data){
                error += (n.second-scalar(n.first,res))*(n.second-scalar(n.first,res));
            }
        }
    }
    else {
        while(error > 0){
            res = zero(N1,N2);
            vecD column;
            column.resize(N1);
            for(size_t mu=0;mu<N2;mu++){
                for(size_t nu=0;nu<N1;nu++){
                    column[nu] = x[mu+N2*nu];
                }
                std::discrete_distribution<int> dist(column.begin(),column.end());
                res[mu+N2*dist(rng)] = 1;
            }
            error = 0;
            for(night n:data){
                error += (n.second-scalar(n.first,res))*(n.second-scalar(n.first,res));
            }
        }
    }

    return res;
}

vecD sampleMB(const vecD&x,const size_t&N,const vecV&data){
    size_t N2 = N*N;
    vecD res = zero(N);
    vecD clean_x = x;
    std::random_device rd;
    std::mt19937 rng(rd());
    for(size_t mu=0;mu<N2;mu++){
        if(clean_x[mu]==1){
            clean_x[mu] = 0;
        }
    }
    std::discrete_distribution<int> dist(x.begin(),x.end());
    res[dist(rng)] = 1;
    return res;
}

vecD sampleMB(const vecD&x,const size_t&N1,const size_t&N2,const vecV&data){
    double cutoff = 9e-1;
    size_t NxN = N1*N2;
    vecD res = zero(N1,N2);
    vecD clean_x = x;
    std::random_device rd;
    std::mt19937 rng(rd());
    for(size_t mu=0;mu<NxN;mu++){
        if(clean_x[mu] >= cutoff){
            clean_x[mu] = 0;
        }
    }
    std::discrete_distribution<int> dist(clean_x.begin(),clean_x.end());
    res[dist(rng)] = 1;
    return res;
}

void mainCSV(str path){
    size_t N = 10;
    vecV data = makeNorm(N);
    data = ReadCSV(path,data,N);
    vecD x = solve(data,N);
    vecD sol = sample(x,N,data);
    std::cout << "x" << std::endl;
    Print(x,N);
    std::cout << "Norm: " << scalar(x,x)/double(N) << std::endl;
    std::cout << std::endl;
    std::cout << "Next night suggestion" << std::endl;
    Print(sol,N);
}

void mainAYTO(str path){
    size_t N1 = 0;
    size_t N2 = 0;
    vecS names1;
    vecS names2;
    vecV data = ReadAYTO(path,N1,N2,names1,names2);
    vecD x = solve(data,N1,N2);
    vecD sol = sample(x,N1,N2,data);
    vecD mb = sampleMB(x,N1,N2,data);
    std::cout << "x" << std::endl;
    Print(x,N1,N2,names1,names2);
    std::cout << "Norm: " << scalar(x,x)/double(std::sqrt(N1*N2)) << std::endl << std::endl;
    std::cout << "Next night suggestion" << std::endl;
    Print(sol,N1,N2,names1,names2);
    std::cout << "Next MatchBox suggestion" << std::endl;
    Print(mb,N1,N2,names1,names2);
}

void mainSelf(){
    size_t N = 10;
    vecV data = makeNorm(N);
    vecD x = solve(data,N);
    vecD solution = sample(x,N,data);
    double score = 0;
    vecD guess;
    size_t night_count = 1;
    while(score < N){
        guess = sampleMB(x,N,data);
        score = scalar(guess,solution);
        data.push_back(night(guess,score));
        x = solve(data,N);
        guess = sample(x,N,data);
        score = scalar(guess,solution);
        data.push_back(night(guess,score));
        x = solve(data,N);
        std::cout << "x" << std::endl;
        Print(x,N);
        std::cout << "Solution" << std::endl;
        Print(solution,N);
        std::cout << "Score: " << score << ", Night: " << night_count << std::endl;
        str dummy;
        std::getline(std::cin,dummy);
        night_count++;
    }

}

size_t findNames(const vecS&pair,const vecS&names1,const vecS&names2,const size_t&N){
    for(size_t i=0;i<N;i++){
        if(names1[i] == pair[0] ){
            for(size_t j=0;j<N;j++){
                if(names2[j] == pair[1]){
                    return i+N*j;
                }
            }
        }
        if(names2[i] == pair[0]){
            for(size_t j=0;j<N;j++){
                if(names1[j]==pair[1]){
                    return j+N*i;
                }
            }
        }
    }
    return -1;
}

int findNames(const vecS&pair,const vecS&names1,const vecS&names2,const size_t&N1,const size_t&N2){
    for(size_t i=0;i<N1;i++){
        if(names1[i] == pair[0]){
            for(size_t j=0;j<N2;j++){
                if(names2[j] == pair[1]){
                    return j+N2*i;
                }
            }
        }
    }
    for(size_t i=0;i<N2;i++){
        if(names2[i] == pair[0]){
            for(size_t j=0;j<N1;j++){
                if(names1[j] == pair[1]){
                    return i+N2*j;
                }
            }
        }
    }
    return -1;
}