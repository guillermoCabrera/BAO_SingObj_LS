/*
 * This is a Local Search implementation to solve multi-objective BAO problem.
 * Solution structure consists of a vector of beams. 
 * Neighborhood move implies an increment (decrement) of one degree over
 * one of the beams in the current solution.
 * To decide among a set of neighbours we can calculate either values of sample
 * points (e.g. Lexicographic values) or gEUD-based functions (e.g. LogFunction).
 * To add any new decision criterion some few changes must be done in this file
 * as well as in the TreatmentPlan class.
 * For each iteration we obtain a local optima in term of the decision criterion.
 * At the end, the algorithm generates a list of files organized as follows:
 * 1.- Best_Solution_"CriterionName"_XX.txt: Shows the best neighbour obtained at each 
 * iteration. XX corresponds to the Local Search iteration.
 * 2.- generatedSolutions_"CriterionName"_XX: Shows all the beam angle cofigurations
 * visited.
 * The file fun_selectBAC.m is an Octave file that generates a file with all
 * the local optima. This file must be the input data for the FMO algorithm 
 * which is the one that will generate the non-dominated points for each
 * local optima obtained here.
 */

package bao_singobj_ls;

import IMRT_Base.*;
import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.BufferedWriter;
import java.io.File;
import java.io.FileReader;
import java.io.FileWriter;
import java.util.Random;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.*;
import java.util.concurrent.Callable;
/*import gurobi.GRB;
import gurobi.GRBException;]*/  

/**
 *
 * @author guille
 */
public class BAO_SingObj_LS {
    public static String technique;
    public static int numOrgans;
    public static int numAngles;
    public static ArrayList<TreatmentPlan> generatedBACs; 
    public static int[][] Vx; //Vx index. % of the volume receiving more than x% of the prescribed dose
                              //One row per organ (usually only for target regions)
    public static int[][] Dx; //Dx index. Minimum dose of the hottest x% of the volume.
                              //One row per organ (usually only for OAR regions)
    
    //public static int poolSize = 3;
    public static Organs[] o;
    public static ArrayList<TreatmentPlan> visitedBACs; 
    public static double[][] ndp; 
    public static ArrayList<TreatmentPlan> localOptima;
    //public static ArrayList<Long[]> voxelIndex[]; 
    //public static DDM M;
    public static String objFunctionName="";
    public static boolean randomInitial, parallelNeighbourhoodGeneration;
    public static int[][] initialBACs;
    public static String pathFile = "", AMPL_PATH;
    public static int[][] beamletSet;
    public static int step, totalObjFuncEval=0;
    public static int iterations, selectionCriterion, neighbourhoodDef;
    public static String jobID;
    public static long globalTimer;
    public static String solver="ipopt", name="", modelLang="";
    public static int neighbourhoodSize, globalIter, globalObjFuncEval, maxIntensity;
    private static double[][] pairsPerformance;
    public static Map<String, List<Integer>> organVoxelList;
    
    public static void main(String[] args) throws IOException, InterruptedException, ExecutionException, Exception{
    
            
//agrs[] = jobID, objFunction option (1 logFunction 2 lexRectum 3 lexBladder,    
        
    /************************************************************
    * Ask user which objective function he/she wants to         * 
    * consider. Options are:                                    *
    * 1- LogFunction                                            *
    * 2- Lexico Rectum
    * 3- Lexico Bladder
    * 4.- Quadratic Penalty Function (QPF)
    *************************************************************/
  
    //check the PATH tha Netbeans sees
//    System.getenv().forEach((k,v) -> {
//    if (k.equals("PATH")) {
//        System.out.println("PATH=" + v);
//    }
//    });


//option = menuInit();
    
    String inputFile = args[1];
    readInputFile("./"+inputFile);
    beamletSet = new int[360/step][4];
    
    /************************************************************
    * Initialise some of the variables of the algorithm         * 
    *************************************************************/
    //Thread.currentThread().setName("0"); //0 means main program... kind of currentSol
    jobID = args[0]; // Used by NESI. Corresponds to the JOBID when submitted using file *.sl
    
    DDM M; M = new DDM(o.length);
    String beamInfoDir = pathFile + "beamsInfo.txt";
    organVoxelList = new HashMap<>();
    
    beamletSet = M.loadNumBixels(beamInfoDir);
    
    for (Organs o1 : o) {
        organVoxelList.put(o1.name,
        
        readVoxelFile(pathFile +"Voxels_" + o1.name + ".txt"));
    }
    
    switch (selectionCriterion){
        case 1: //SteepestDescent
            name = "steepestDescent";
            break;
        case 2: //Next Descent
            name = "nextDescent";
            break;
    }
    switch (neighbourhoodDef){
        case 1: //+-StepSize
            name = name + "_Step";
            break;
        case 2: //Random
            name = name + "_random";
            break;
        case 3: //PairPerformance
            name = name + "_pairs";
            getNeigboursPairsPerformance(neighbourhoodSize);
            break;
    }
  
     /******************Start Iterations***************************
    * Each Iteration leads to a Local Optima                    * 
    *************************************************************/        
    
    localOptima = new ArrayList<>();
    String finalBACsFile; //"LogFunction", "ConvexLogFunction", "UnconstrainedWeightedSum", "ULogFunction", "WeightedSum", "VariableWeights", "AdaptiveWeightedSum", "LexicoRectum", "LexicoBladder", "gEUDConstrained_Rectum", "gEUDConstrained_Bladder", "UnconstQuadError", "gEUDConstQuadError" (maicholl)
    finalBACsFile = "./Results/"+objFunctionName+"/"+jobID+"singObj_"+name+"_finalBACs_"+ objFunctionName + "_" + numAngles +"Beams_step"+step+".txt";
        
    neighbourhoodSize = numAngles * 2; //Two neighbours per beam angle; 
    generatedBACs = new ArrayList<>(); //Those BACs that have been generated    
    visitedBACs = new ArrayList<>(); //Those BACs whose neighbourhood has been generated
    /*************************************************************  
    * Create CheckFile. Allows us to shut down the algorithm     *
    * ***********************************************************/
    BufferedWriter bwCheckFile=null;
    File checkFile = new File("./checkFiles/"+jobID+"checkFile.txt");
    if (checkFile.exists()){
        bwCheckFile = new BufferedWriter(new FileWriter(checkFile, true));
        writeLine("Remove this file if you want the process to be stopped\n" , bwCheckFile);
        bwCheckFile.close();
    }else{
        bwCheckFile = new BufferedWriter(new FileWriter(checkFile));
        writeLine("Remove this file if you want the process to be stopped\n" , bwCheckFile);
        bwCheckFile.close();
    }
    globalObjFuncEval = 0;
    globalTimer = System.currentTimeMillis();
    for(globalIter = 0; globalIter<iterations; globalIter++){
        localSearch();
        localOptima.get(globalIter).printSol(finalBACsFile);
    }
    System.out.println("Total Objective Function Evaluations: "+globalObjFuncEval+"\n");
    System.out.println("Total Time (secs): "+(System.currentTimeMillis()-globalTimer)/1000+"\n");
}
    
    public static void generateDDM(TreatmentPlan sol, String processName) throws FileNotFoundException, IOException{
        DDM M = new DDM(o.length);
        System.out.println("Generating DDM...");
        for (Organs o1 : o) {
            //Read Intesities of ALL Beam Angles 'j' for organ 'y'
            for (int j = 0; j<sol.beams; j++) {
                sol.selAngles[j].readIntensities(pathFile, o1);
            }
            M.writeDDM(sol.beamlets, sol.selAngles, o1, processName + "DDM_", processName);
            o1.totalVoxels = M.voxelIndex[o1.index].size();
        }
        System.out.println("");    
    }
    
    public static void generateDDM_Sparse(
        TreatmentPlan sol,
        String processName
        //DDM_Sparse ddmSparse
        ) throws Exception {
        String organName ="";
        String outputFolder="./";
        System.out.println("Generating sparse DDM for configuration...");

        int[] angles = new int[sol.beams];
        for (int j = 0; j < sol.beams; j++) {
            angles[j] = sol.selAngles[j].index;
        }
        
        DDM_Sparse ddmSparse = new DDM_Sparse(pathFile, organVoxelList);
        ddmSparse.prepareBeamletsForAngles(o, angles, outputFolder, processName);
        //for (int j = 0; j < sol.beams; j++) {
        //    angles[j] = sol.selAngles[j].index;
            for (Organs o1 : o) {
                //datFile = processName + "DDM_" + organName + ".dat";
                ddmSparse.writeDDMForOrgan(o1.name, outputFolder, processName);
                
                //ddmSparse.buildDDMForAngles(organName,angles,outputFolder, processName,true);
                o1.totalVoxels = ddmSparse.totalVoxelsPerOrgan.get(o1.name);
            }
        //}

        System.out.println("✔ Sparse DDMs generated.\n");
    }


    
    public static TreatmentPlan generateInitialBAC(TreatmentPlan currentSol) throws IOException{
        Random r = new Random();
        System.out.println("First BAC (" + jobID + "):");
        ArrayList<Integer> auxAng = new ArrayList<>();
        auxAng.add(r.nextInt(360/step)*step);
        /*while (auxAng.get(0)%step != 0){
            auxAng.set(0,auxAng.get(0)-1);
        }*/
        int auxCounter = 1;
        
        while(auxAng.size() < currentSol.beams){
            boolean auxFlag;
            do{
                
                auxFlag = true;
                auxAng.add(r.nextInt(360/step)*step);
                /*while (auxAng.get(auxCounter)%step != 0){
                    auxAng.set(auxCounter,auxAng.get(auxCounter)-1);
                }*/
                for (int j=0;j<auxCounter;j++){
                    int max = Math.max(auxAng.get(auxCounter), auxAng.get(j));
                    int min = Math.min(auxAng.get(auxCounter), auxAng.get(j));
                    if (max-min < 20){
                        auxFlag = false;
                    }
                    if (max-min >= 175 && max-min <= 185){
                        auxFlag = false;
                    }
                }
                if (!auxFlag){
                    auxAng.remove(auxCounter);
                }
            }while (!auxFlag);
            auxCounter++;
        }
        Collections.sort(auxAng);
        
        for (int i=0;i<currentSol.beams;i++){
            //Si los angulos fueron generados del 0 al 359 hay que usar esta otra linea
            if(step==1){
                currentSol.selAngles[i]=new Beam(beamletSet[auxAng.get(i)][1],auxAng.get(i),pathFile);
            }else{
                currentSol.selAngles[i]=new Beam(beamletSet[auxAng.get(i)/step][1],auxAng.get(i),pathFile);
            }
            currentSol.selAngles[i].intensity = (ArrayList<double[]>[])new ArrayList[o.length];
            currentSol.selAngles[i].init=currentSol.beamlets;
            currentSol.beamlets=currentSol.beamlets + currentSol.selAngles[i].beamlets;
            System.out.println(currentSol.selAngles[i].index +"("+currentSol.selAngles[i].init+")"+ " - ");
            
        }
        return (currentSol);
        //System.out.println("(TotalBeamlets: "+currentSol.beamlets + " )");
    }
    
    public static TreatmentPlan  generateInitialBAC(int[] b, TreatmentPlan currentSol) throws IOException{
        System.out.println("First BAC (" + jobID + "):");
        ArrayList<Integer> auxAng = new ArrayList<>();
        for (int i= 0; i< b.length; i++){
            auxAng.add(b[i]);
        }
        //Collections.sort(auxAng);
        for (int i=0;i<currentSol.beams;i++){
            //Ojo con los indices. Si los angulos fueron generados del 0 al 71 hay que usar esta linea
            //currentSol.selAngles[i]=new Beam(beamletSet[auxAng.get(i)/step][1],auxAng.get(i),pathFile);
            //Si los angulos que fueron generados del 0 al 359 hay que usar esta otra linea
            if (!"IMPT".equals(technique)){
                currentSol.selAngles[i]=new Beam(beamletSet[auxAng.get(i)][1],auxAng.get(i),pathFile);
            }else{
                currentSol.selAngles[i]=new Beam(beamletSet[auxAng.get(i)][1],auxAng.get(i),pathFile, "IMPT");
            }
            currentSol.selAngles[i].intensity = (ArrayList<double[]>[])new ArrayList[o.length];
            currentSol.selAngles[i].init=currentSol.beamlets;
            currentSol.beamlets=currentSol.beamlets + currentSol.selAngles[i].beamlets;
            System.out.println(currentSol.selAngles[i].index +"("+currentSol.selAngles[i].init+")"+ " - ");   
        }
        return (currentSol);
        //System.out.println("(TotalBeamlets: "+currentSol.beamlets + " )");
    }
    
    public static int[][] getNeigboursBasedOnStepSize(TreatmentPlan sol, int ns){
        int[][] auxAngles= new int[ns][numAngles];
        int neighbour = 0, angle;        
        for (int j = 0; j<numAngles;j++){
            for (int i = 0; i<numAngles;i++){
                auxAngles[neighbour][i]=sol.selAngles[i].index;
                auxAngles[neighbour+1][i]=sol.selAngles[i].index;
            }
            if (auxAngles[neighbour][j] > 0 & auxAngles[neighbour][j]< 360-step){
                angle=(int)auxAngles[neighbour][j];
                auxAngles[neighbour][j]=angle-step;
                auxAngles[neighbour+1][j]=angle+step;
            }else{
                if (auxAngles[neighbour][j]==0){
                    auxAngles[neighbour][j]=360 - step;
                    auxAngles[neighbour+1][j]=0 + step;
                }else if (auxAngles[neighbour][j] == (360 - step)){
                    angle=(int)auxAngles[neighbour][j];
                    auxAngles[neighbour][j]=angle-step;
                    auxAngles[neighbour+1][j]=0;
                }
            }
            neighbour = neighbour+2;
        }
        return auxAngles;
    }
    
    public static void getNeigboursPairsPerformance(int ns) throws IOException{
        int numBeams = 2; //they are pairs!
        int angle;
        TreatmentPlan pair = new TreatmentPlan(0, 0, numBeams, numOrgans);
        pairsPerformance = new double[360/step][360/step];
        pair.beams=numBeams;
        for (int i = 0; i<(360/step);i++){
            angle = i*step;
            pair.selAngles[0]=new Beam(beamletSet[angle][1],angle);
            pair.selAngles[0]=new Beam(beamletSet[angle][1],angle);
            pair.selAngles[0].intensity = (ArrayList<double[]>[])new ArrayList[o.length];
            pair.selAngles[0].init=pair.beamlets;
            pair.beamlets= pair.selAngles[0].beamlets;
            for (int j = 0; j<(360/step);j++){
                pair.selAngles[1]=new Beam(beamletSet[angle][1],angle);
                pair.selAngles[1].intensity = (ArrayList<double[]>[])new ArrayList[o.length];
                pair.selAngles[1].init=pair.beamlets;
                pair.beamlets= pair.beamlets+pair.selAngles[1].beamlets;
                generateDDM(pair, jobID);
                pair.generateReferencePoint(o, objFunctionName, jobID, solver, AMPL_PATH);
                pairsPerformance[i][j] = pair.singleObjectiveValue;
                pair.beamlets= pair.selAngles[0].beamlets;
            }
        }
    }
    
    public static int[][] getNeigboursRandomBeam(TreatmentPlan sol, int ns){
        int[][] auxAngles= new int[ns][numAngles];
        int neighbour = 0;
        int[] newAngles=new int[2];
        Random r = new Random();
        
        /*Generates New Angles that will be inserted in the selAngles*/
        for (int j = 0; j<2;j++){
            boolean flag=true;
            do{
                newAngles[j]=r.nextInt(360/step)*step;
                for (int i = 0; i<sol.selAngles.length;i++){
                    if(sol.selAngles[i].index==newAngles[j]){
                        flag=false;
                        break;
                    }
                }
            }while(!flag);
        }
        
        for (neighbour = 0; neighbour<ns;neighbour++){
            for (int i = 0; i<numAngles;i++){
                auxAngles[neighbour][i]=sol.selAngles[i].index;
            }
        }
        for (int j = 0; j<newAngles.length;j++){
            for (int i = 0; i<numAngles;i++){
                auxAngles[j*numAngles+i][i]=newAngles[j];
            }
        }
        for (int i = 0; i<numAngles;i++){
             bubbleSort(auxAngles[i]);   
        }
        return auxAngles;
    }
    
    public static TreatmentPlan[] generateNeighbourhood(TreatmentPlan sol, 
            int ns, int[][] bs, String cFile) throws IOException, InterruptedException, ExecutionException, Exception{
        int angle;
        int[][] auxAngles = new int[ns][numAngles];
        TreatmentPlan[] nhood = new TreatmentPlan [ns];
        
        System.out.print("GENERATING NEIGHBOURHOOD FOR BAC: " );
        for (int j = 0; j<numAngles;j++){
            System.out.print(sol.selAngles[j].index + " - " );
        }
        System.out.println();
        /**********Calculate BAC to be Visited**********
        * We generate (2 * #beams) neighbours of our   *
        * current solution. Each beam angle is modified*
        * in +/- "step" degrees.                       *
        ***********************************************/
        if(selectionCriterion==1){
            auxAngles=getNeigboursBasedOnStepSize(sol,ns);
        }else if(selectionCriterion==2){
            auxAngles=getNeigboursRandomBeam(sol,ns);
        }else if(selectionCriterion==3){
            getNeigboursPairsPerformance(ns);
            //auxAngles = pairsPerformance;            
        }
    
        
        /**********Neighbours Evaluation************
        * Evaluate neighbours that must be visited *
        *******************************************/
        if (parallelNeighbourhoodGeneration){
            //getNeighbour[] gNeighbour = new getNeighbour[ns]; //Callables
            Future<TreatmentPlan>[] ft = new Future[ns]; //Callables
            ExecutorService pool = Executors.newFixedThreadPool(ns);
            //create Callables and FutureTasks
            for (int i = 0; i<ns;i++){
                Callable<TreatmentPlan> gNeighbour = new getNeighbour(auxAngles[i], sol, cFile, Integer.toString(i+1), o);
                ft[i] = new FutureTask<>(gNeighbour);
                ft[i] = pool.submit(gNeighbour);
            }
            for (int i = 0; i<ft.length;i++){
                nhood[i] = new TreatmentPlan(0,0,numAngles, numOrgans); 
                nhood[i].updateSol(ft[i].get());
            }
            pool.shutdown();
        }else{
            ArrayList<Integer> auxGenerated = new ArrayList<>();
            Random r = new Random(); 
            for (int i = 0; i<ns;i++){
             auxGenerated.add(i);
            }
            while(auxGenerated.size()>0){
                int i = auxGenerated.get(r.nextInt(auxGenerated.size()));
                /**********Setting Up neighbours************
                *******************************************/
                nhood[i] = new TreatmentPlan(0,0,numAngles, numOrgans);
                nhood[i].beams=numAngles;
                for (int j = 0; j<numAngles;j++){
                    angle = (int) auxAngles[i][j];
                    nhood[i].selAngles[j]=new Beam(bs[angle][1],angle,pathFile,"IMPT" );
                    nhood[i].selAngles[j].intensity = (ArrayList<double[]>[])new ArrayList[o.length];
                    nhood[i].selAngles[j].init=nhood[i].beamlets;
                    //System.out.println(nhood[i].selAngles[j].index + "(" + nhood[i].selAngles[j].init + ") - " + nhood[i].selAngles[j].beamlets);
                    nhood[i].beamlets= nhood[i].beamlets+nhood[i].selAngles[j].beamlets;
                }
                int auxIndex=generatedBefore(nhood[i].selAngles); //auxIndex<0 means no generated before
                if (auxIndex<0){
                    if("AMPL".equals(modelLang)){
                        
                        //generateDDM(nhood[i], jobID); SE reemplaza por DDM_Sparse
                        generateDDM_Sparse(nhood[i],jobID);
                        //To liberate memory space
                        for (int j=0; j<nhood[i].beams;j++){
                            nhood[i].selAngles[j].intensity=null;
                        }
                    }else{
                        for (Organs o1 : o) {
                        //Read Intesities of ALL Beam Angles 'j' for organ 'y'
                            for (int j = 0; j<nhood[i].beams; j++) {
                                nhood[i].selAngles[j].readIntensities(pathFile, o1);
                            }
                        }
                    }
                    nhood[i].intensity=new double[nhood[i].beamlets];

                    /*******************************************
                    * Update Intensity values. To speed up opt *
                    * process. Only beamlets from common beams *
                    * are updated. Beamlets belonging to the   *
                    * new beam will be set at zero.            *
                    *******************************************/
                    if (true){ // if false, all the optimization will start with the intensity vector set to 1 (very inefficient)
                        System.arraycopy(getNewIntensityVector(sol, nhood[i].selAngles, nhood[i].beamlets), 0, nhood[i].intensity, 0,nhood[i].beamlets);
                    }
                    /*******************************************
                    * Make the optimization process.           *
                    *******************************************/
                    nhood[i].generateReferencePoint(o, objFunctionName, jobID, solver, AMPL_PATH);
                    nhood[i].getVxDx(jobID, o, Vx, Dx);
                    generatedBACs.add(nhood[i]);
                    totalObjFuncEval++;
                }else{
                    nhood[i].updateSol(generatedBACs.get(auxIndex));
                }
                nhood[i].printSol(cFile);
                for(int j=0;j<auxGenerated.size();j++){
                    if (auxGenerated.get(j) == i){
                        auxGenerated.remove(j);
                    }
                
                }
                
                /*Only for NEXT DESCENT Local Search*/
                if (name=="nextDescent" && nhood[i].singleObjectiveValue<sol.singleObjectiveValue){
                    break; //return a neighbourhood with only one solution better than the current solution
                }
                
            }
        }
         System.out.println("*****************************************" );
        System.out.println("*    NEIGHBOURHOOD HAS BEEN GENERATED   *" );
        System.out.println("*****************************************" );
        return nhood;
    }
  
  public static TreatmentPlan getBestNeighbour(TreatmentPlan[] nhood, int ns){
        double bestValue= 10000;
        int bestIndex= 0;
        for (int i = 0; i<ns;i++){
            if (nhood[i] != null){
                if (nhood[i].singleObjectiveValue<bestValue && nhood[i].singleObjectiveValue>0){
                    bestValue = nhood[i].singleObjectiveValue;
                    bestIndex = i;
                }
            }
        }
        return nhood[bestIndex];
    }
    
  public static void addNewVisitedBAC(TreatmentPlan sol){
      visitedBACs.add(sol);
    }
  
  
  public static int generatedBefore(Beam[] angles){
      boolean flag=true;
      int index = -1;
      for (int i=0;i<visitedBACs.size();i++){
          flag=true;
          for (int j=0;j<numAngles;j++){
            if (visitedBACs.get(i).selAngles[j].index != angles[j].index){
                flag=false;
                break;
            }
          }
          if (flag){
              index=i;
              break;
          }
      }
      return index;
    }

  public static void savePoint(Beam[] angles, double[] gEUD, int count){
             for (int j = 0; j<numAngles; j++){
                ndp[count][j]=angles[j].index;
             }
             for (int j = numAngles; j<numAngles+numOrgans; j++){
                ndp[count][j]=gEUD[j-numAngles];
             }
  }
  
  
  public static double[] getNewIntensityVector(TreatmentPlan s, Beam[] n, int nBlts) throws IOException{
  
  //Identify what angles from s are not in n. The algorithm should be modified in case 
  //the number of angles of n different from s is more than 1
  
  int indexInS=0, indexInN=0;
  boolean flag;
  
  
  for(int i=0; i<s.selAngles.length;i++ ){
      flag=false;
      for(int j=0; j<n.length;j++ ){
          if (n[j].index == s.selAngles[i].index){
              flag=true;
              break;
          }
      }
      if (!flag){
          indexInS = i;
      }
  }
  
  double[] x = new double[nBlts];
  for(int j=0; j<n.length;j++ ){
      flag=false;
      for(int a=0; a<s.selAngles.length;a++){ //busca si el beam de n esta en s
          if (n[j].index == s.selAngles[a].index){
                if (n[j].beamlets == s.selAngles[a].beamlets){ //just checking
                    System.arraycopy(s.intensity, s.selAngles[a].init, x, n[j].init, s.selAngles[a].beamlets);
                    flag = true;
                    break;
                }else{
                    System.out.println("!!!!!!!!!!!!!!!Error number of beamlets!!!!!!!!!!!!!!!!!");
                }
          }
    }
    if (!flag){
        indexInN = j;
        if (n[indexInN].beamlets == s.selAngles[indexInS].beamlets){
            for(int b=0; b < s.beams;b++){
                int sFirstBeamlet=0, sLastBeamlet=0, nFirstBeamlet=0, nLastBeamlet=0;
                sFirstBeamlet=s.selAngles[b].init;
                sLastBeamlet = s.selAngles[b].init + s.selAngles[b].beamlets;
                if (b != indexInS){
                    for(int a=0; a < n.length;a++){
                        if (n[a].index == s.selAngles[b].index){
                            nFirstBeamlet=n[a].init;
                            nLastBeamlet=n[a].init+n[a].beamlets;
                            break;
                        }
                    }
                }else{
                    nFirstBeamlet=n[indexInN].init;
                    nLastBeamlet=n[indexInN].init+n[indexInN].beamlets;
                }
                System.arraycopy(s.intensity, sFirstBeamlet, x, nFirstBeamlet, s.selAngles[b].beamlets);
            }     
        }else{
            for(int b=0; b < s.beams;b++){
                int sFirstBeamlet=0, sLastBeamlet=0, nFirstBeamlet=0, nLastBeamlet=0;
                sFirstBeamlet=s.selAngles[b].init;
                sLastBeamlet = s.selAngles[b].init + s.selAngles[b].beamlets;
                if (b != indexInS){
                    for(int a=0; a < n.length;a++){
                        if (n[a].index == s.selAngles[b].index){
                            nFirstBeamlet=n[a].init;
                            nLastBeamlet=n[a].init+n[a].beamlets;
                            break;
                        }
                    }
                    System.arraycopy(s.intensity, sFirstBeamlet, x, nFirstBeamlet, s.selAngles[b].beamlets);
                }else{
                    nFirstBeamlet=n[indexInN].init;
                    nLastBeamlet=n[indexInN].init+n[indexInN].beamlets;
                    double[] zeros= new double[Math.min(s.selAngles[b].beamlets, n[indexInN].beamlets)];
                    System.arraycopy(zeros, 0, x, nFirstBeamlet, zeros.length);
                }
                
            }
        }
    }
  }
  
  /*###############################################################*/
  BufferedWriter bwFile = null ;
  File intensityFile = new File("./intensitiesRecord");
  if (intensityFile.exists()) {
    bwFile = new BufferedWriter(new FileWriter(intensityFile, true));
  }else{
    bwFile = new BufferedWriter(new FileWriter(intensityFile));
  }
  String cBAC="", nBAC="";
  for (Beam selAngle : s.selAngles) {
    cBAC = cBAC + selAngle.index + "-";
  }
  for (Beam n1 : n) {
    nBAC = nBAC + n1.index + "-";
  }
  writeLine(cBAC + " /\t/ " + nBAC +"\n",bwFile);
  for(int j=0;j< Math.max(s.beamlets, nBlts);j++){
      if(j<s.beamlets && j< nBlts){
          writeLine(s.intensity[j] + " \t " + x[j],bwFile);
          if (s.intensity[j] != x[j]){
              writeLine("*\n",bwFile);
          }else{
              writeLine("\n",bwFile);
          }
      }else{
          if(j<s.beamlets){
              writeLine(s.intensity[j] + " \t        " + "\n",bwFile);
          }else{
              writeLine("          \t " + x[j],bwFile);
          }
      }
  }
  writeLine(" ###################### \n",bwFile);
  bwFile.close();
  
  /*###############################################################*/
  
  return x;
  }
  
  public static void writeLine(String l, BufferedWriter bw) throws IOException{	
	bw.write(l);
  }
  
  public static List<Integer> readVoxelFile(String filePath)
        throws IOException {

    List<Integer> voxels = new ArrayList<>();

    try (BufferedReader br = new BufferedReader(new FileReader(filePath))) {
        String line;
        while ((line = br.readLine()) != null) {
            line = line.trim();
            if (!line.isEmpty()) {
                voxels.add(Integer.valueOf(line));
            }
        }
    }
    return voxels;
}

  
  public static void localSearch() throws InterruptedException, ExecutionException, IOException, Exception{
        totalObjFuncEval=0;
        TreatmentPlan currentSol, bestNeighbour;
        String bestFile="", currentFile = "", summaryDir="";
        Random r = new Random();
        long localTimer = System.currentTimeMillis();
        File checkFile = new File("./checkFiles/"+jobID+"checkFile.txt");
        int iterationsCounter, iterationsLimit;
        String folderName = "./Results/"+objFunctionName+"/";
        File folder = new File(folderName);
        if(!folder.exists()){
            if(folder.mkdirs()){
                System.out.println("Se creó carpeta: " + folderName);
            }else{
                System.out.println("Error al crear carpeta: " + folderName);
            } 
        }
        
        bestFile = folderName+jobID+"singObj_"+name+"bestSolution_"+objFunctionName+"_"+numAngles+"Beams_step"+step+"_"+globalIter+".txt";
        currentFile = folderName+jobID+"singObj_"+name+"generatedSolution_"+objFunctionName+"_"+numAngles+"Beams_step"+step+"_"+globalIter+".txt";
        summaryDir = folderName+jobID+"singObj_"+name+"summary_"+objFunctionName+"_"+numAngles+"Beams_step"+step+"_"+globalIter+".txt";
        
        currentSol = new TreatmentPlan(0,0,numAngles, numOrgans);
        currentSol.beams=numAngles;
        for(int i=0;i<numAngles;i++){
            try {
                currentSol.selAngles[i] = new Beam(0,0);
                currentSol.selAngles[i].intensity = (ArrayList<double[]>[])new ArrayList[o.length];
            } catch (IOException ex) {
                ex.printStackTrace();
            }
        }
        
        try {
            /*************First Beam Angle Configuration*************
            * Set (randomly) the first beam angle configuration     *
            * We select the beam angles and calculate the total     *
            * number of beamlets                                    *
            ********************************************************/
            TreatmentPlan auxCurrentSol = new TreatmentPlan(0,0,numAngles, numOrgans);
            if (randomInitial){
                auxCurrentSol.updateSol(generateInitialBAC(currentSol));
            }else{
                auxCurrentSol.updateSol(generateInitialBAC(initialBACs[globalIter], currentSol));
            }
            currentSol.updateSol(auxCurrentSol);
        } catch (IOException ex) {
            ex.printStackTrace();
        }
        
        try {
        /**************Local Search**************
        * Create DDM by reading the intensities *
        * and writing the DDM files. Also we    *
        * create a voxelIndex for each Organ    *
        ****************************************/ 
           if("AMPL".equals(modelLang)){
                //generateDDM(currentSol, jobID); Reemplazado por Sparse
                generateDDM_Sparse(currentSol,jobID);
                //To liberate memory space
                for (int j=0; j<currentSol.beams;j++){
                    currentSol.selAngles[j].intensity=null;
                }
            }else{
                for (Organs o1 : o) {
                //Read Intesities of ALL Beam Angles 'j' for organ 'y'
                    for (int j = 0; j<currentSol.beams; j++) {
                        currentSol.selAngles[j].readIntensities(pathFile, o1);
                    }
                }
            }
        } catch (FileNotFoundException ex) {
            ex.printStackTrace();
        } catch (IOException ex) {
            ex.printStackTrace();
        }
        
        
        /**********Local Search**********/
        
        
        //Initialize LS parameters
        boolean endCriterion=false;

        /******Setting up currentSol******
        * Create a current solution based*
        * on previously selected beams   *
        *********************************/ 
        currentSol.intensity=new double[currentSol.beamlets];
        for (int i=0; i<currentSol.intensity.length; i++){
            currentSol.intensity[i]=1;
        }

        /*##########################################################
        # Generate the reference point. If we want to add a new    # 
        # objective function as an option, we need to modify       #
        # the method "generateReferencePoint" in the treatmentPlan #
        # class.                                                   # 
        ###########################################################*/ 
        
        System.out.print("Generating Reference point....");
        try {
            currentSol.generateReferencePoint(o, objFunctionName, jobID, solver, AMPL_PATH);
            currentSol.getVxDx(jobID, o, Vx, Dx);
            totalObjFuncEval++;
            generatedBACs.add(currentSol);
        } catch (IOException ex) {
            ex.printStackTrace();
        }
        System.out.println("done!");
        /******Update List of Visited BACs******
        * The visited BAC is included into the *
        * visited currentFileBAC list and is printed out  *
        * to the corresponding files           *
        ***************************************/ 
        addNewVisitedBAC(currentSol); //Add Angles and Reference Point
        currentSol.printSol(currentFile);
        currentSol.printSol(bestFile);
        iterationsCounter=0;
        iterationsLimit=180;
        while (!endCriterion){
            
            /****Generating neighbourhood list****
            * For each generated neighbour, the *
            * reference point is calculated and *
            * the corresponding BAC is included *
            * in the visited BAC list           *
            *************************************/
            TreatmentPlan[]neighbourhood= new TreatmentPlan[neighbourhoodSize];
            neighbourhood = generateNeighbourhood(currentSol, neighbourhoodSize, beamletSet, currentFile);
            
            /****Select Next Current Solution****
            ************************************/
            bestNeighbour = new TreatmentPlan(0,0,numAngles, numOrgans);
            bestNeighbour.updateSol(getBestNeighbour(neighbourhood,neighbourhoodSize));
            
            /*************Evaluate End Criterion*************
            * If the objective value of the best neighbour *
            * is not better than the current solution, we  *
            * have a local optima. Otherwise, current      *
            * solution is updated and we perform the LS    * 
            * again.                                       *
            ***********************************************/
            if (bestNeighbour.singleObjectiveValue<currentSol.singleObjectiveValue){
                currentSol.updateSol(bestNeighbour);
                System.out.println("New Best Sol Found : " + currentSol.singleObjectiveValue);
                System.out.print("Beam Angle Configuration : ");
                for (int i = 0; i<numAngles;i++){
                    System.out.print(" " + currentSol.selAngles[i].index + " - "  );
                }
                System.out.println();
                System.out.print("gEUD Values : ");
                for (int i = 0; i<numOrgans;i++){
                    System.out.print(" " + currentSol.gEUD[i] + " - "  );
                }
                System.out.println();
                try {
                    currentSol.printSol(bestFile);
                } catch (IOException ex) {
                    ex.printStackTrace();
                }
                iterationsCounter++;
                /*Additional Stop Criterion for the k-opt algorithms*/
                if(iterationsCounter > iterationsLimit){
                    endCriterion=true;
                }
                
            }else{
                endCriterion=true;
            }
            if (!checkFile.exists()) {
                endCriterion = true;
                System.out.println("ALGORITHM HAS BEEN SHUT DOWN. CHECKFILE NOT FOUND");
            }
        }
        System.out.println ("Local Optima Found");
        System.out.println("Final Time: " + (System.currentTimeMillis()-localTimer)/1000);
        System.out.println("Best Obj Function Value: " + currentSol.singleObjectiveValue);
        System.out.print("Beam Angle Configuration : ");
        for (int i = 0; i<numAngles;i++){
            System.out.print(" " + currentSol.selAngles[i].index + " - "  );
        }
        System.out.println();
        System.out.print("gEUD Values : ");
        for (int i = 0; i<numOrgans;i++){
            System.out.print(" " + currentSol.gEUD[i] + " - "  );
        }
        globalObjFuncEval = globalObjFuncEval + totalObjFuncEval;
        printSummary(summaryDir, localTimer, Integer.toString(globalIter) , currentSol);
        localOptima.add(currentSol);
    

}

  public static void readInputFile(String dir) throws IOException{
        
        String sp="\t";
        File f = new File(dir);
        BufferedReader fileIn = new BufferedReader(new FileReader(f));
        String line = "";
        line=fileIn.readLine();
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                technique = auxReader[0];
                break;
            }
            line=fileIn.readLine();
        }
        //read numbero of Organs and angles
        line=fileIn.readLine();
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                numOrgans = Integer.parseInt(auxReader[0]);
                numAngles = Integer.parseInt(auxReader[1]);
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //Go to the next input line
        while(line != null){
            if (!line.contains("%")){
                break;
            }
            line=fileIn.readLine();
        }
        //Info Organs
        o = new Organs[numOrgans];
        
        while(line != null){
            if (!line.contains("%")){
                for (int y=0;y<numOrgans;y++){
                    String[] auxReader = line.split(sp);
                    o[y]=new Organs(
                        auxReader[0], 
                        Integer.parseInt(auxReader[1]), 
                        Double.parseDouble(auxReader[2]),
                        Integer.parseInt(auxReader[3]),
                        Integer.parseInt(auxReader[4]),
                        Integer.parseInt(auxReader[5]),
                        Integer.parseInt(auxReader[6]),
                        Integer.parseInt(auxReader[7]),
                        Integer.parseInt(auxReader[8]),
                        Integer.parseInt(auxReader[9]), 
                        Integer.parseInt(auxReader[10]),
                        Integer.parseInt(auxReader[11]), 
                        Integer.parseInt(auxReader[12]), 
                        Boolean.parseBoolean(auxReader[13]));
                    line=fileIn.readLine();
                }
                break;
            }
            line=fileIn.readLine();
        }
        //get path to data
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                pathFile=auxReader[0];
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //get path to AMPL file
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                AMPL_PATH=auxReader[0];
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //get option (objective function: : "LogFunction", "ConvexLogFunction", "UnconstrainedWeightedSum", "ULogFunction", 
        //"WeightedSum", "VariableWeights", "AdaptiveWeightedSum", "LexicoRectum", "LexicoBladder", "gEUDConstrained_Rectum", 
        //"gEUDConstrained_Bladder", "UnconstQuadError", "gEUDConstQuadError" (maicholl))
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                objFunctionName=auxReader[0];
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //get selectionCriterion (1 = LS, 2 = nextDescent)
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                selectionCriterion=Integer.parseInt(auxReader[0]);
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //get Neighbourhood Definition (1 = +/- stepsize, 2 = random, 3= PairsPerfomance)
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                neighbourhoodDef=Integer.parseInt(auxReader[0]);
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //get stepsize
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                step=Integer.parseInt(auxReader[0]);
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //get iterations
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                iterations=Integer.parseInt(auxReader[0]);
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //get solver (ipopt - Gurobi - CPLEX) and modelling Language (AMPL - JUMP - JLib4Gurobi)
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                solver=auxReader[0];
                modelLang=auxReader[1];
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //get Parallel neighbour generation flag
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                parallelNeighbourhoodGeneration=Boolean.parseBoolean(auxReader[0]);
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        
        //get Vx Index. % of the volume receiving more than x% of the prescribed dose
        Vx = new int[numOrgans][];
        while(line != null){
            if (!line.contains("%")){
                while(!line.contains("%")){
                    String[] auxReader = line.split(sp);
                    Vx[Integer.parseInt(auxReader[0])]=new int[auxReader.length-1];
                    for(int i=1;i<auxReader.length;i++){
                        Vx[Integer.parseInt(auxReader[0])][i-1]=Integer.parseInt(auxReader[i]);
                    }
                    line=fileIn.readLine();
                }
                break;
            }
            line=fileIn.readLine();
        }
        
        //get Dx Index. Minimum dose of the hottest x% of the volume
        Dx = new int[numOrgans][];
        while(line != null){
            if (!line.contains("%")){
                while(!line.contains("%")){
                    String[] auxReader = line.split(sp);
                    Dx[Integer.parseInt(auxReader[0])]=new int[auxReader.length-1];
                    for(int i=1;i<auxReader.length;i++){
                        Dx[Integer.parseInt(auxReader[0])][i-1]=Integer.parseInt(auxReader[i]);
                    }
                    line=fileIn.readLine();
                }
                break;
            }
            line=fileIn.readLine();
        }
        //get maxIntensity
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                maxIntensity=Integer.parseInt(auxReader[0]);
                line=fileIn.readLine();
                break;
            }
            line=fileIn.readLine();
        }
        //get initial BACs
        initialBACs = new int[iterations][numAngles];
        
        while(line != null){
            if (!line.contains("%")){
                String[] auxReader = line.split(sp);
                if (!auxReader[0].equals("none")){
                    randomInitial=false;
                    for (int i=0; i<iterations;i++){
                        for (int j=0; j<numAngles;j++){
                            initialBACs[i][j]= Integer.parseInt(auxReader[j]);
                        }
                        line=fileIn.readLine();
                        auxReader = line.split(sp);
                    }
                }else{
                    randomInitial = true;
                }
                break;
            }
            line=fileIn.readLine();
        }
        fileIn.close();
  }
  

 public static void printSummary(String dirFile, long localTimer, String iter, TreatmentPlan currentSol) throws IOException{
      BufferedWriter bwFile = null ;
      File summaryFile = new File(dirFile);
        if (summaryFile.exists()) {
            bwFile = new BufferedWriter(new FileWriter(summaryFile, true));
        }else{
            bwFile = new BufferedWriter(new FileWriter(summaryFile));
        }
        writeLine("############## ITER " +iter+ "##############\n",bwFile);
        writeLine("Total Obj. Func. Eval.      :\t"+totalObjFuncEval+"\n",bwFile);
        writeLine("Total Time (secs)           :\t"+(System.currentTimeMillis()- localTimer)/1000+"\n",bwFile);
        writeLine("Total Objective Function Evaluations (Cummulative):\t"+globalObjFuncEval+"\n",bwFile);
        writeLine("Total Time (cummulative):\t"+(System.currentTimeMillis()- globalTimer)+"\n",bwFile);
        //writeLine("Counter:\t"+counter[0]+ "\t" +counter[1]+ "\t" +counter[2]+ "\t" 
        //     +counter[3]+ "\t" +counter[4]+ "\t" +counter[5]+ "\n",bwFile);
        bwFile.close();
  }  

 public static class getNeighbour implements Callable<TreatmentPlan> {
    private int[] auxAngles;
    private TreatmentPlan sol;
    private final String cFile;
    private final String processName;
    private Organs[] org;
  
    public getNeighbour(int[] auxAng, TreatmentPlan currentSol, String cF, String neighbourNum, Organs[] auxOrg){
        Thread.currentThread().setName(neighbourNum);
        this.processName = jobID + "_" + Thread.currentThread().getName();
        System.out.println("Generating Neighbour Num: " + processName);
        auxAngles = new int[numAngles];
        System.arraycopy(auxAng, 0, auxAngles, 0, auxAngles.length);
        sol = new TreatmentPlan(0,0,numAngles, numOrgans);
        sol.updateSol(currentSol);
        cFile = cF;
        this.org = new Organs[auxOrg.length];
        for (int y=0;y<auxOrg.length;y++){
            this.org[y] = new Organs(auxOrg[y].name,auxOrg[y].index, auxOrg[y].weight, auxOrg[y].voxelEnd, auxOrg[y].totalDose, auxOrg[y].penaltyUnderdose,
            auxOrg[y].penaltyOverdose, auxOrg[y].doseUB, auxOrg[y].doseLB, auxOrg[y].desiredDose, auxOrg[y].a, auxOrg[y].v, auxOrg[y].totalVoxels, auxOrg[y].isTarget);
        }
    }
    
    
    @Override
    public TreatmentPlan call() throws Exception {
        int angle;    
        TreatmentPlan neighbour = new TreatmentPlan(0,0,numAngles, numOrgans);
        neighbour.beams=numAngles;
                
        for (int j = 0; j<numAngles;j++){
            angle = (int) auxAngles[j];
            neighbour.selAngles[j]=new Beam(beamletSet[angle][1],angle,pathFile );
            neighbour.selAngles[j].intensity = (ArrayList<double[]>[])new ArrayList[o.length];
            neighbour.selAngles[j].init=neighbour.beamlets;
            neighbour.beamlets= neighbour.beamlets+neighbour.selAngles[j].beamlets;
        }
        int auxIndex=generatedBefore(neighbour.selAngles); //auxIndex<0 means no generated before
        if (auxIndex<0){
            if(modelLang=="AMPL"){
                //generateDDM(neighbour, this.processName); //reemplazado por DDM_sparse
                generateDDM_Sparse(neighbour,jobID);
                //To liberate memory space
                for (int j=0; j<neighbour.beams;j++){
                    neighbour.selAngles[j].intensity=null;
                }
            }
            synchronized(o){
                //generateDDM(neighbour, this.processName);
                for (int y=0;y<o.length;y++){
                    this.org[y].updateOrgans(o[y]);
                }
            }
            
            neighbour.intensity=new double[neighbour.beamlets];

            /*******************************************
            * Update Intensity values. To speed up opt *
            * process. Only beamlets from common beams *
            * are updated. Beamlets belonging to the   *
            * new beam will be set at zero.            *
            *******************************************/
            System.arraycopy(getNewIntensityVector(sol, neighbour.selAngles, neighbour.beamlets), 0, neighbour.intensity, 0,neighbour.beamlets);
            /*******************************************
            * Run the optimization process.           *
            *******************************************/
            neighbour.generateReferencePoint(this.org, objFunctionName, this.processName, solver, AMPL_PATH);
            neighbour.getVxDx(this.processName, this.org, Vx, Dx);
            synchronized(visitedBACs){
                //addNewVisitedBAC(neighbour); //Add Angles and Reference Point
                generatedBACs.add(neighbour);
            }
            totalObjFuncEval++;
        }else{
            neighbour.updateSol(generatedBACs.get(auxIndex));
        }
        neighbour.printSol(cFile);
        return neighbour;
    }
}
 public static void bubbleSort(int[] arr) {  
        int n = arr.length;  
        int temp = 0;  
         for(int i=0; i < n; i++){  
                 for(int j=1; j < (n-i); j++){  
                          if(arr[j-1] > arr[j]){  
                                 //swap elements  
                                 temp = arr[j-1];  
                                 arr[j-1] = arr[j];  
                                 arr[j] = temp;  
                         }  
                          
                 }  
         }
    }
}



