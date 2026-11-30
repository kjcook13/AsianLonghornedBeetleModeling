# Asian Longhorned Beetle Infestation Modeling
Asian Longhorned Beetle (ALB) infestation modeling

Abstract:
Managing Asian longhorned beetle (Anoplophora glabripennis; ALB) infestations is a priority in both North America and Europe. Damage and decay in infested trees can cause dangerous limb breakage and tree failure. We investigated management scenarios for reducing ALB spread in forests in Massachusetts, Ohio, New York, and South Carolina, U.S. We developed a data-driven spatial model of infested tree populations using USDA-APHIS field data collected in each state. The model simulated infestations and projected future spread. Calibrated simulations agreed strongly with field observations, particularly in Massachusetts and New York, where the 10th–90th percentile simulation intervals covered nearly all observed years. Distance to the nearest infested neighbor strongly influenced whether a tree became infested, while tree size and a lower source pressure were associated with a tree remaining uninfested. Simulating management efforts, we evaluated how survey radius and annual survey frequency affected infestation levels over time. Greater management efforts stopped or slowed infestations sooner, but sometimes resulted in removing more uninfested, high-risk host trees. This model provides a tool for forecasting ALB spread within forested areas, assessing the probability that trees become newly infested during ongoing infestations, evaluating tradeoffs between early detection and removing high risk trees, and comparing management strategies to guide surveyors.

# Shiny Application Tool
Please use ShinyApp via R/RStudio on your device. 
    - Download R: https://www.r-project.org/
    - Download RStudio: https://posit.co/download/rstudio-desktop/
    - Install/Set-up R ShinyApp: https://shiny.posit.co/r/getstarted/shiny-basics/lesson1/

This novel application was developed for field scientists visualize ALB infestation data and model the infestation data over years. The user may upload their field data and run the various codes to study the spatial relationships of the data, simulate the infestation data provided, and simulate scenarios of the infestations over years. 

## Step-By-Step Application Instructions
1.  Download the ZIP folder containing the application codes. The ZIP folder is located in the subfolder in this repository called "R Codes". Once downloaded, unzip the folder. Double click on the R file called "app.R". The code will open in RStudio.
![tree data tab](Images/Run%20App.png)

2.  In the top right corner of the code block, click "Run App". The application will appear in a new window. Application instructions can be found on the "Getting started" tab of the application.

 ![Getting started tab](Images/Getting%20Started.png)

3.  Proceed to the tab, "Tree data".
   1. Upload CSV dataset. Select the units. Select "Process tree data". Check the image to the right to ensure that the uploaded data is correct. Download the updated CSV.
   2. "BeetlesPresentFirstYear"? Select "Seed from BeetlesPresentFirstYear" only when your file includes the first-year infestation field.
   3. For visualizations on the results page, choose the background type. This allows user to view the simulations overlaid on GIS images.

 ![tree data tab](Images/read%20data.png)
 
 ![tree data tab](Images/input%20data%20table.png)

 ![tree data tab](Images/gis%20option.png)

4. Proceed to the tab, "Prepare model inputs".
    1.	Set the large and small radii, and the survey radius.
    2.	Run “Spatial analysis” by selecting "calculate" then "prepare" or upload a saved RDS file if you have already used this calculator.
    4.	Run “SP Score” by selecting "calculate" then "prepare" or upload a saved RDS file if you have already used this calculator.
    5.	Run “DBH” by selecting "calculate" then "prepare" or upload a saved RDS file if you have already used this calculator.
    6.	Run “Nearest Neighbor” by selecting "calculate" then "prepare" or upload a saved RDS file if you have already used this calculator.
    7.	Run "Build neighbor indexes" by selecting "Build neighbor indexes".

 ![tree data tab](Images/Spatial%20Settings.png)

  ![tree data tab](Images/Analyses.png)

5. Proceed to the next tab, “Run Simulation”.

6. Set the length of your simulation in years. Choose the number of full simulations you would like to run, "Number of Independent Simulations". Set Beetle generation time (1-3 years). If you would like to set a seed, enter any number into the "Random Seed". Set the number of Survey Events per Year. Set the Detection Rate per Survey. Set the number of Removal Events per Year. Set Removal Preference to 1) infestation density, 2) cost, or 3) random. If you want to see how the simulation progresses at each time step, check the box for "Keep annual tree snapshots".

 ![tree data tab](Images/Simulation%20Inputs.png)

7. Run Simulation!

8. Proceed to the next tab, "Results" to view and download all desired outputs. 

![tree data tab](Images/example%20outputs.png)

![tree data tab](Images/example%20year%20result.png)

![tree data tab](Images/download%20results.png)

![tree data tab](Images/example%20result%20table.png)


# Information about the background codes included in the Zip folder.
The R codes for each function file can be found in the ZIP folder of this repository "R Codes" folder. Below you will find the instructions for running the individual R codes without using the application. The codes are listed and explained in order of use.

1. "ABMProcedure.R"
    - The code houses all of the source codes. It begins by locating your local folder directory where the code is stored. This also ensures that the outputs are saved to the same folder at later steps. By running this code, the user is running all of the function files sequentially and then running the simulation as the last line of the code.
    - This code also contains the configuration settings. The settings include:
       - The short and long radii values (default: Short = 0.3048 km (1000ft), Long =  0.6096 km (2000ft)
       - Visualization modes: Static, Dynamic, 
       - Simulation length in years
       - Survey Events per Year
       - Detection rate per survey
       - Removal count per year
       - Survey radius in kilometers
       - Beetle Generation Time (1-3 years)
       - Set Removal Preference: Infestation Density, Cost, or Random
       - Removal events per year
2. "Initialize.R"
    - This function file initializes the agent based model by making sure that all of the necessary packages are installed on the user's R library and sets the storage paths.
3. "Preprocessing.R"
    - This code reads the users data CSV in the directory, and reformats the file with the correct columns names. It also removes any rows with errors or empty values. The output is an updated CSV file.
4. "LambdaCalculator.R"
    - This code computes the spatial analysis of the data points in the user's CSV file. The output is an .rds file containing the spatial analysis.
6. "SPScoreCalculator.R"
    - This code computes the SP score (source pressure score) of the data points in the user's CSV file, using the lambda spatial analysis. The output is an .rds file containing the SP scores.
8. "DBHCalculator.R"
    - This code computes the DBH analysis (diameter at breast height) of the data points in the user's CSV file. The output is an .rds file containing the DBH analysis.
10. "NearestNeighborCalculator.R"
    - This code computes the nearest neighbor analysis of the data points in the user's CSV file. The output is an .rds file containing the nearest neighbor analysis.
12. "ProxMatrix.R"
    - This code computes the proximity matrix for the short and long radii, as well as the detection radii defined in the "ABMProcedure.R" code. This code must be run in conjunction with the following "ALB_ABM.R" because the long proximity matrix is usually too large of a file to download. The short proximity matrix is saved to an .rds file. The long proximity matrix and the detection proximity matrix is stored in the user's cache. All outputs are used in the "ALB_ABM.R" code. 
14. "ALB_ABM.R"
    - This code runs the agent based model simulation using all of the files computed in the previous code calculators. The output consists of plots for the agent populations over time and visualizations of the data points over time.


