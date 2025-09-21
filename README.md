# Battery Ageing Analysis – OCV Reconstruction

This project reconstructs full-cell OCV curves from half-cell OCP data to identify ageing mechanisms in lithium-ion batteries.  
It estimates Loss of Lithium Inventory (LLI) and Loss of Active Material (LAM) for anode and cathode electrodes,
by fitting aged OCV data against fresh reference electrodes.

## Project Structure
- Test_Data/ → Excel input files  
  - OCV_fresh.xlsx  
  - OCP_anode_halfcell.xlsx  
  - OCP_cathode_halfcell.xlsx  
  - OCV_aged_cycle_XX.xlsx  
- Source/OCV_model.m → Main MATLAB script (run this first)  

## How to Run
1. Place all required `.xlsx` files inside `Test_Data/`.  
2. Open Source folder and click run in the "OCV_model.m". 
3. Run:

