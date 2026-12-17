/**********************************************************************
*   This software is part of the grant PID2021-122955OB-C41
*   and by 'ERDF A way of making Europe'.
*
***********************************************************************
*                      PULSEPROCESS
*
*  File:       pulseprocess.cpp
*  Developers: Beatriz Cobo
* 	           cobo@ifca.unican.es
*              IFCA
*              Maite Ceballos
*              ceballos@ifca.unican.es
*              IFCA
*                                                                     
***********************************************************************/

/******************************************************************************
DESCRIPTION:

The purpose of this package is to support utilities related to find pulses.

MAP OF SECTIONS IN THIS FILE:

 - 1. lpf_boxcar
 - 2. differentiate
 - 3. findMeanSigma
 - 4. medianKappaClipping
 - 5. getB
 - 6. getPulseHeight
 - 7. RS_filter
 - 8. find_model_energies
 - 9. find_model_maxDERs
 - 10. find_model_samp1DERS
 - 11. interpolate_model
 - 12. findPulsesCAL
 - 13. findTstartCAL
 - 14. InitialTriggering
 - 15. FindSecondaries
 - 16. find_model_samp1DERsNoReSCLD
 - 17. smoothDerivative
 - 18. FindSecondariesSTC
 - 19. noDetect
 - 20. offsetAveragingFilter
 - 21. smoothDerivative_causal
 - 22. kernelNOcausal
 - 23. derivativeProcess
 - 24. boxcarLength

*******************************************************************************/

#include "pulseprocess.h"
#include "integraSIRENA.h"
#include <limits>

/***** SECTION 1 ************************************************************
* lpf_boxcar function: This function implements a low pass filtering using a box-car (moving average) in the time domain.
*
* The box-car function performs a temporal average over n samples:
*
* x_(i-1) = (sum(i=0,n-1)(Ii))/n	x_(i) = (sum(i=1,n)(Ii))/n
*
* If the filter cut-off frequency is fc, the box-car length n is approximately (1/fc) × samprate.
*
* According to Jan:
* 	sinc(f1)=0.6 where f1=1/(2pi*scaleFactor)
*	sinc(0.5)~0.6 => f1~0.5
*   	sinc(fc)=0, sinc(1)=0 => fc=1
*   	fc=kf1 => fc~2f1
*
* - Declare variables
* - Define the LPF in the frequency domain and the box-car in the time domain
* - Work with a lengthened input vector to avoid artifacts at the last boxLength windows
* - Apply the box-car window by shifting it along the (lengthened) input vector
* - Free allocated GSL vectors
*
*  The function returns:
*    1: Function cannot run
*    3: Cut-off frequency too high (effectively no filtering)
*    4: Cut-off frequency too low
*
* Parameters:
* - invector: Input/Output vector (non-filtered input vector/filtered input vector)
* - szVct: Size of the invector
* - scaleFactor: Scale factor
* - sampleRate: Sampling frequency (samples per second)
******************************************************************************/
int lpf_boxcar (gsl_vector **invector, int szVct, double scaleFactor, int sampleRate)
{
	string message = "";
	char valERROR[256];
	
	// Declare variables
	gsl_vector *invectorAux;
	gsl_vector *invectorAux1;
	int boxLength;	//Time domain
	double boxSum = 0.0;

	// Define the LPF (frequency domain) and the box-car function (time domain) (call 'boxcarLength')
	boxLength = boxcarLength(scaleFactor, sampleRate);

	if (boxLength >= szVct)	        return(4);

	// It is going to work with a longer vector to not have fake results for the last boxLength windows
	// (due to not having n samples to take into account)
	// It is not necessary to check the allocation because 'boxLength' is 1 at least
	invectorAux = gsl_vector_alloc(szVct+boxLength);
	invectorAux1 = gsl_vector_alloc(szVct+boxLength);
	for (int i=0;i<szVct;i++)
	{
		gsl_vector_set(invectorAux,i,gsl_vector_get(*invector,i));	// 'i' already correct in the for
	}
	double value = gsl_vector_get(*invector,szVct-1);
	for (int i=szVct;i<szVct+boxLength;i++)
	{
		if (value > 0) 		value = value-0.01*value;
		else if (value< 0)	value = value+0.01*value;
		gsl_vector_set(invectorAux,i,value);				// 'i' already correct in the for
	}

	// Apply the box-car window by shifting it along the (lengthened) input vector 
	for (int i=0;i<boxLength;i++)
	{
		boxSum = boxSum + gsl_vector_get(invectorAux,i);
	}
	gsl_vector_set(invectorAux1,0,boxSum/boxLength);			// 'i' already correct in the for

	if (invectorAux->size-boxLength-1+1 > invectorAux1->size-1)
	{
		sprintf(valERROR,"%d",__LINE__+8);
		string str(valERROR);
		message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
        str.clear();
		EP_PRINT_ERROR(message,EPFAIL);
	}
	for (int i=0;i<(int)(invectorAux->size-boxLength);i++)
	{
		boxSum = boxSum - gsl_vector_get(invectorAux,i) + gsl_vector_get(invectorAux,i+boxLength);
		gsl_vector_set(invectorAux1,i+1,boxSum/boxLength);		
	}

	if (invectorAux->size-boxLength+boxLength-2+1 > invectorAux1->size-1)
	{
		sprintf(valERROR,"%d",__LINE__+8);
		string str(valERROR);
		message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
        str.clear();
		EP_PRINT_ERROR(message,EPFAIL);
	}
	for (int i=0;i<boxLength-1;i++)
	{
		boxSum = boxSum - gsl_vector_get(invectorAux,invectorAux->size-boxLength+i);
		gsl_vector_set(invectorAux1,invectorAux->size-boxLength+i+1,boxSum/(boxLength-i-1));
	}

	for (int i=0;i<szVct;i++)
	{
		gsl_vector_set(*invector,i,gsl_vector_get(invectorAux1,i));	// 'i' already correct in the for
	}

	// Free allocated GSL vectors
	gsl_vector_free(invectorAux); invectorAux = 0;
	gsl_vector_free(invectorAux1); invectorAux1 = 0;
	
	if (boxLength == 1)	return(3);

    message.clear();
    
	return (EPOK);
}
/*xxxx end of SECTION 1 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 2 ************************************************************
* differentiate function: This function applies the derivative method (x_i-x_(i-1)) to the input vector
*
* The derivative method provides more greater sensitivity for handling piled-up pulses.
* In addition, small variations in the baseline will not have a significant effect.*
*
* Parameters:
* - invector: Input/Output GSL vector (non-differentiated vector as input, differentiated vector as output)
* - szVct: Size of invector
******************************************************************************/
int differentiate (gsl_vector **invector,int szVct)
{
	for (int i=0; i<szVct-1; i++)
	{
 		gsl_vector_set(*invector,i,gsl_vector_get(*invector,i+1)-gsl_vector_get(*invector,i));
 	}
	gsl_vector_set(*invector,szVct-1,gsl_vector_get(*invector,szVct-2));
	//gsl_vector_set(*invector,szVct-1,-999);

	return (EPOK);
}
/*xxxx end of SECTION 2 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 3 ************************************************************
* findMeanSigma function: This function calculates the mean and the standard deviation of the input vector
* 
* Parameters:
* - invector: Input GSL vector
* - mean: Mean of the elements of 'invector'
* - sigma: Standard deviation of the elements of 'invector'
******************************************************************************/
int findMeanSigma (gsl_vector *invector, double *mean, double *sigma)
{
	// Declare variables
	int size = invector->size; // Size of the input vector
	// To calculate the mean
	bool veryBig = false;
    double suma = 0.0;

	// Mean
	for (int i=0;i<size;i++)
	{
        if (gsl_vector_get(invector,i)>1e10)
		{
			veryBig =true;
			break;
		}
	}
	
	if (veryBig == false)
	{
        *mean = 0.0;
        for (int i=0;i<size;i++)
        {
            *mean = *mean + gsl_vector_get(invector,i);
        }
        *mean = *mean/size;
		// Standard deviation
        for (int i=0;i<size;i++)
        {
            suma = suma + pow(gsl_vector_get(invector,i)-*mean,2.0);
        }
        *sigma = sqrt(suma/(size-1));
	}
	else	// To avoid an inf in IO or a NAN in JUPITER
	{
		*mean = 1e10;
		*sigma = 1e10;
	}

	return EPOK;
}
/*xxxx end of SECTION 3 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 4 ************************************************************
* medianKappaClipping function: This function calculates a threshold in the first derivative of the record using
*                               a Kappa-clipping method (replacing points beyond mean+-Kappa*sigma with the median).
*
* - Declare variables
* - Calculate median of the input vector
* - Replace values out of the range (mean+-Kappa*sigma) with the median (it is trying to look for the baseline)
* - Repeat iteratively until no points are beyond kappa*sigma
* - Set threshold as mean+nSigmas*sigma ('+' because pulses in the derivative are assumed positive)
*
* Parameters:
* - invector: First derivative of the (filtered) record
* - Kappa: Range factor around the mean
* - stopCriteria: Maximum percentage allowed to stop the iteration (%)
* - nSigmas: Number of sigmas to calculate the threshold (mean + nSigmas*sigma)
* - boxLPF: Length of the low-pass filtering box-car
* - threshold: Output variable containing the calculated threshold
******************************************************************************/
int medianKappaClipping (gsl_vector *invector, double kappa, double stopCriteria, double nSigmas, int boxLPF, double *threshold)
{
	string message = "";
	char valERROR[256];

	// Declare variables
	int size = invector->size; // Size of the input vector
	double mean1, sg1;
	double mean2, sg2;
	gsl_vector_view temp;
	// Variables to remove input vector elements higher than the maximum excursion (kappa*sg)
	int i;							// To go through the elements of a vector
	int cnt;						// Number of points inside the excursion (mean+-excursion)
	// It is not necessary to check the allocation because 'invector' size must already be > 0
	gsl_vector *invectorNew = gsl_vector_alloc(size);	// Auxiliary vector
        
	// To calculate the median
	double median;

	// Median
    gsl_vector_memcpy(invectorNew,invector);
    gsl_sort_vector(invectorNew);
    if (size%2 == 0)	//Even
    {
        median = (gsl_vector_get(invectorNew,(int) (size/2)-1)+gsl_vector_get(invectorNew,(int) (size/2)))/2;
    }
    else                    //Odd
    {
        median = gsl_vector_get(invectorNew,(int) (size/2));
    }

	gsl_vector_memcpy(invectorNew,invector);

	// Iterate until no points out of the maximum excursion (kappa*sigma)
	do
	{
		if ((size-boxLPF-1 < 1) || (size-boxLPF-1 >(int)invectorNew->size))
		{
			sprintf(valERROR,"%d",__LINE__+5);
			string str(valERROR);
			message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
            str.clear();
			EP_PRINT_ERROR(message,EPFAIL);
		}
		temp = gsl_vector_subvector(invectorNew,0,size-boxLPF-1);
		if (findMeanSigma (&temp.vector, &mean1, &sg1))
		{
			message = "Cannot run findMeanSigma routine for kappa-sigma iteration";
			EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
		}
		i = 0;
		cnt = 0;

		while (i<(int)invectorNew->size)
		{
			if ((gsl_vector_get(invectorNew,i) >= mean1 + kappa*sg1) || (gsl_vector_get(invectorNew,i) <= mean1 - kappa*sg1))
			// HARDPOINT!!!!!!!!!!!!!!!!!!! (kappa)
			{
				if ((i < 0) || (i > (int)(invectorNew->size-1)))
				{
					sprintf(valERROR,"%d",__LINE__+5);
					string str(valERROR);
					message = "Setting with <= 0 size in line " + str + " (" + __FILE__ + ")";
                    str.clear();
					EP_PRINT_ERROR(message,EPFAIL);
				}
				gsl_vector_set(invectorNew,i,median);
				cnt++;
			}
			i++;
		}

		if (cnt != 0)
		// Some points of the invector have been replaced with the median
		{
			temp = gsl_vector_subvector(invectorNew,0,size-boxLPF-1);
			if (findMeanSigma (&temp.vector, &mean2, &sg2))
			{
				message = "Cannot run findMeanSigma routine for kappa-sigma iteration after replacement with the median";
				EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
			}
		}
		else
		// No points of the invector have been replaced with the median
		{
			mean2 =mean1;
			sg2 = sg1;
		}

	} while (fabs((mean2-mean1)/mean1)>(stopCriteria/100.0));	// HARDPOINT!!!!!!!!!!!!!!!!!!! (stopCriteria)

	// Establish the threshold as mean+nSigmas*sigma
	*threshold = mean2+nSigmas*sg2;	// HARDPOINT!!!!!!!!!!!!!!!!!!! (nSigmas)

	gsl_vector_free(invectorNew); invectorNew= 0;
    
    message.clear();

	return EPOK;
}
/*xxxx end of SECTION 4 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 5 ************************************************************
* getB function: This function calculates the sum, B, of lb digitized data samples of a pulse-free interval immediately
*       before the each pulse. If the pulse-free interval before the current pulse is lower than lb, B is calculated with the available
*       number of samples. If there is not a pulse-free interval before the pulse, it is looked for it after the current pulse.
*       The number of samples of the pulse-free interval used to calculate B is stored in the lb vector.
*
* First of all, the auxiliary variable 'Baux' is initialized to -999 and all the elements of the lb vector are equal to the 'LbT' input variable in samples.
* Then, the code is divided into 2 *if* statements:
* 
*  - When the current pulse is the first pulse into the record:
*  	- tstart>=lb => Sum lb samples
*  	- 0<tstart<lb => Sum the available number of samples (although the available number of samples was lower than lb)
*  	- tstart=0 => If there is not a pulse-free interval before the pulse, it is looked for it after the current pulse
*  - When the current pulse is not the first pulse into the record:
*  	- tstart_(i)-tend_(i-1)>=lb => Sum lb samples
*  	- 0<tstart_(i)-tend_(i-1)<lb => Sum the available number of samples (although the available number of samples was lower than lb)
*  	- If there is not a pulse-free interval before the pulse, it is looked for it after the current pulse
*
* If 'Baux' is still -999, a pulse-free interval can not be found to apply the running sum filter. This has to be taken into account,
* out of the function, to try to get a usable B.
* 
* Parameters:
* - vectorin: Input record
* - tstart: Starting time of the pulses into the record
* - nPulses: Number of pulses into the record
* - lb: Vector containing the baseline averaging length used for each pulse
* - sizePulse:  Size of the pulse in samples
* - B: In general, sum of the Lb digitized data samples of a pulse-free interval immediately before the current pulse
* - rmsB: In general, rms of the baseline related to a pulse-free interval immediately before the current pulse
****************************************/
int getB(gsl_vector *vectorin, gsl_vector *tstart, int nPulses, gsl_vector **lb, int sizepulse, gsl_vector **B, gsl_vector **rmsB)
{
	string message = "";
	char valERROR[256];

	// Declare variables
	// It is not necessary to check the allocation because 'tstart' size must already be > 0
	*B = gsl_vector_alloc(tstart->size);
	gsl_vector_set_all(*B,-999);
    *rmsB = gsl_vector_alloc(tstart->size);
	gsl_vector_set_all(*rmsB,-999);
	double Baux = -999;
	double tendprev;

	// Auxiliary variables
	gsl_vector *input;
	gsl_vector_view temp;		// In order to handle with gsl_vector_view (subvectors)
	
	double mean, sigma;

    if (nPulses != 0)
    {
        if ((nPulses-1 >(int)(tstart->size-1)))
        {
            sprintf(valERROR,"%d",__LINE__+8);
            string str(valERROR);
            message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
            str.clear();
            EP_PRINT_ERROR(message,EPFAIL);
        }
        
        for (int i=0;i<nPulses;i++)
        {
            gsl_vector_set(tstart,i,(int)(gsl_vector_get(tstart,i)));	
        }
        
        for (int i=0;i<nPulses;i++)
        {
            if (i == 0)     // First pulse into a record		
                /*  Current pulse
                      //\\          /\     /\       /\
                 (1) //  \\  (2)   /  \(3)/  \ (4) /  \    (5)
                 ----      --------    ---    -----    ----------*/
            {
                if (gsl_vector_get(tstart,0)>=gsl_vector_get(*lb,0))
                    // tstart>=lb => Sum lb samples
                    // length_(1)>=lb
                {
                    if ((input = gsl_vector_alloc(gsl_vector_get(*lb,0))) == 0)
                    {
                        sprintf(valERROR,"%d",__LINE__-2);
                        string str(valERROR);
                        message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                    }
                    
                    if ((gsl_vector_get(tstart,0)-gsl_vector_get(*lb,0) < 0) || (gsl_vector_get(tstart,0)-gsl_vector_get(*lb,0) > vectorin->size-2)
                        || (gsl_vector_get(*lb,0) < 1) || (gsl_vector_get(*lb,0) >vectorin->size-(gsl_vector_get(tstart,0)-gsl_vector_get(*lb,0))))
                    {
                        sprintf(valERROR,"%d",__LINE__+6);
                        string str(valERROR);
                        message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    temp = gsl_vector_subvector(vectorin,gsl_vector_get(tstart,0)-gsl_vector_get(*lb,0),gsl_vector_get(*lb,0));
                    if (gsl_vector_memcpy(input, &temp.vector) != 0)
                    {
                        sprintf(valERROR,"%d",__LINE__-2);
                        string str(valERROR);
                        message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    
                    // Sum all the elements of 'input'
                    if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                    {
                        message = "Cannot run gsl_vector_Sumsubvector routine when tstart>=lb";
                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                    }
                    if (findMeanSigma (input, &mean, &sigma))
                    {
                        message = "Cannot run findMeanSigma in getB";
                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                    }
                    gsl_vector_free(input); input = 0;
                }
                else if ((gsl_vector_get(tstart,0)<gsl_vector_get(*lb,0)) && (gsl_vector_get(tstart,0)>1))
                    // 0<tstart<lb => Sum the available number of samples (although the available number of samples was lower than lb)
                    // 0<length_(1)<lb
                {
                    if ((input = gsl_vector_alloc(gsl_vector_get(tstart,0))) == 0)
                    {
                        sprintf(valERROR,"%d",__LINE__-2);
                        string str(valERROR);
                        message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                    }
                    
                    if ((gsl_vector_get(tstart,0) < 1) || (gsl_vector_get(tstart,0) >vectorin->size))
                    {
                        sprintf(valERROR,"%d",__LINE__+5);
                        string str(valERROR);
                        message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    temp = gsl_vector_subvector(vectorin,0,gsl_vector_get(tstart,0));
                    if (gsl_vector_memcpy(input, &temp.vector) != 0)
                    {
                        sprintf(valERROR,"%d",__LINE__-2);
                        string str(valERROR);
                        message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    
                    // Sum all the elements of 'input'
                    if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                    {
                        message = "Cannot run gsl_vector_Sumsubvector routine when tstart<lb";
                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                    }
                    gsl_vector_set(*lb,0, gsl_vector_get(tstart,0));
                    if (findMeanSigma (input, &mean, &sigma))
                    {
                        message = "Cannot run findMeanSigma in getB";
                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                    }
                    gsl_vector_free(input); input = 0;
                }
                else	// If there is not a pulse-free interval before the pulse, it is looked for it after the current pulse
                {
                    for (int j=1;j<nPulses;j++)
                        // (2),(3),(4) and (5) are analyzed
                        // When 0<length_(j)<lb => 'break' => Out of the 'for' loop
                    {
                        tendprev = gsl_vector_get(tstart,j-1)+sizepulse-1;
                        if (tendprev >= vectorin->size)
                        {
                            tendprev = vectorin->size-1;
                        }
                        
                        if (gsl_vector_get(tstart,j)-tendprev > 0)
                        {
                            if (gsl_vector_get(tstart,j)-tendprev >= gsl_vector_get(*lb,0))
                                // length_(j)>=lb (j/=nPulses)
                            {
                                if ((input = gsl_vector_alloc(gsl_vector_get(*lb,0))) == 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                }
                                
                                if ((gsl_vector_get(tstart,j)-gsl_vector_get(*lb,0) < 0) || (gsl_vector_get(tstart,j)-gsl_vector_get(*lb,0) > vectorin->size-2)
                                    || (gsl_vector_get(*lb,0) < 1) || (gsl_vector_get(*lb,0) >vectorin->size-(gsl_vector_get(tstart,j)-gsl_vector_get(*lb,0))))
                                {
                                    sprintf(valERROR,"%d",__LINE__+5);
                                    string str(valERROR);
                                    message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                temp = gsl_vector_subvector(vectorin,gsl_vector_get(tstart,j)-gsl_vector_get(*lb,0),gsl_vector_get(*lb,0));
                                if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                
                                // Sum all the elements of input
                                if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                {
                                    message = "Cannot run gsl_vector_Sumsubvector routine when no pulse free interval before the pulse";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                if (findMeanSigma (input, &mean, &sigma))
                                {
                                    message = "Cannot run findMeanSigma in getB";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                gsl_vector_free(input); input = 0;
                                
                                break;
                            }
                            else if ((gsl_vector_get(tstart,j)-tendprev < gsl_vector_get(*lb,0)) && (gsl_vector_get(tstart,j)-tendprev > 1))
                                // 0<length_(j)<lb (j/=nPulses)
                            {
                                if ((input = gsl_vector_alloc(gsl_vector_get(tstart,j)-tendprev-1)) == 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                }
                                
                                if ((tendprev+1 < 0) || (tendprev+1 > vectorin->size-2)
                                    || (gsl_vector_get(tstart,j)-tendprev-1 < 1) || (gsl_vector_get(tstart,j)-tendprev-1 >vectorin->size-(tendprev+1)))
                                {
                                    sprintf(valERROR,"%d",__LINE__+5);
                                    string str(valERROR);
                                    message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                temp = gsl_vector_subvector(vectorin,tendprev+1,gsl_vector_get(tstart,j)-tendprev-1);
                                if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                gsl_vector_set(*lb,0,gsl_vector_get(tstart,j)-tendprev-1);
                                
                                // Sum all the elements of input
                                if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                {
                                    message = "Cannot run gsl_vector_Sumsubvector routine when no pulse free interval before the pulse";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                if (findMeanSigma (input, &mean, &sigma))
                                {
                                    message = "Cannot run findMeanSigma in getB";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                gsl_vector_free(input); input = 0;
                                
                                break;
                            }
                            else
                            {
                                for (int jj=0;jj<nPulses;jj++)	// From the current pulse
                                    // (2),(3),(4) and (5) are analyzed
                                    // When 0<length_(j)<lb => 'break' => Out of the 'for' loop
                                {
                                    tendprev = gsl_vector_get(tstart,jj)+sizepulse-1;
                                    if (tendprev >= vectorin->size)
                                    {
                                        tendprev = vectorin->size-1;
                                    }
                                    if ((jj < nPulses-1) && (gsl_vector_get(tstart,jj+1)-tendprev > 0)) // Not last pulse into a row=event
                                    {
                                        if (gsl_vector_get(tstart,jj+1)-tendprev >= gsl_vector_get(*lb,0))
                                        {
                                            if ((input = gsl_vector_alloc(gsl_vector_get(*lb,0))) == 0)
                                            {
                                                sprintf(valERROR,"%d",__LINE__-2);
                                                string str(valERROR);
                                                message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                            }
                                            
                                            if ((gsl_vector_get(tstart,jj+1)-gsl_vector_get(*lb,0) < 0) || (gsl_vector_get(tstart,jj+1)-gsl_vector_get(*lb,0) > vectorin->size-2)
                                                || (gsl_vector_get(*lb,0) < 1) || (gsl_vector_get(*lb,0) > vectorin->size-(gsl_vector_get(tstart,jj+1)-gsl_vector_get(*lb,0))))
                                            {
                                                sprintf(valERROR,"%d",__LINE__+5);
                                                string str(valERROR);
                                                message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            temp = gsl_vector_subvector(vectorin,gsl_vector_get(tstart,jj+1)-gsl_vector_get(*lb,0),gsl_vector_get(*lb,0));
                                            if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                            {
                                                sprintf(valERROR,"%d",__LINE__-2);
                                                string str(valERROR);
                                                message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            
                                            // Sum all the elements of input
                                            if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                            {
                                                message = "Cannot run gsl_vector_Sumsubvector routine when no first pulse in row & tstart-tendprev >= lb";
                                                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                            }
                                            if (findMeanSigma (input, &mean, &sigma))
                                            {
                                                message = "Cannot run findMeanSigma in getB";
                                                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                            }
                                            gsl_vector_free(input); input = 0;
                                            
                                            break;
                                        }
                                        else if ((gsl_vector_get(tstart,jj+1)-tendprev < gsl_vector_get(*lb,0)) && ((gsl_vector_get(tstart,jj+1)-tendprev>1)))
                                        {
                                            if ((input = gsl_vector_alloc(gsl_vector_get(tstart,jj+1)-tendprev-1)) == 0)
                                            {
                                                sprintf(valERROR,"%d",__LINE__-2);
                                                string str(valERROR);
                                                message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                            }
                                            
                                            if ((tendprev+1 < 0) || (tendprev+1 > vectorin->size-2)
                                                || (gsl_vector_get(tstart,jj+1)-tendprev-1 < 1) || (gsl_vector_get(tstart,jj+1)-tendprev-1 > vectorin->size-(tendprev+1)))
                                            {
                                                sprintf(valERROR,"%d",__LINE__+5);
                                                string str(valERROR);
                                                message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            temp = gsl_vector_subvector(vectorin,tendprev+1,gsl_vector_get(tstart,jj+1)-tendprev-1);
                                            if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                            {
                                                sprintf(valERROR,"%d",__LINE__-2);
                                                string str(valERROR);
                                                message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            
                                            // Sum all the elements of input
                                            if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                            {
                                                message = "Cannot run gsl_vector_Sumsubvector routine when no first pulse in row & tstart-tendprev < lb";
                                                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                            }
                                            if (0 >(int)((*lb)->size-1))
                                            {
                                                sprintf(valERROR,"%d",__LINE__+5);
                                                string str(valERROR);
                                                message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            gsl_vector_set(*lb,0,gsl_vector_get(tstart,jj+1)-tendprev-1);
                                            if (findMeanSigma (input, &mean, &sigma))
                                            {
                                                message = "Cannot run findMeanSigma in getB";
                                                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                            }
                                            gsl_vector_free(input); input = 0;
                                            
                                            break;
                                        }
                                    }
                                    
                                    if (jj == nPulses-1)	// Last pulse into the record
                                        // (5) is analyzed
                                    {
                                        if (vectorin->size-tendprev >= gsl_vector_get(*lb,0))
                                        {
                                            if ((input = gsl_vector_alloc(gsl_vector_get(*lb,0))) == 0)
                                            {
                                                sprintf(valERROR,"%d",__LINE__-2);
                                                string str(valERROR);
                                                message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                            }
                                            
                                            if ((tendprev < 0) || (tendprev > vectorin->size-2)
                                                || (gsl_vector_get(*lb,0) < 1) || (gsl_vector_get(*lb,0) > vectorin->size-tendprev))
                                            {
                                                sprintf(valERROR,"%d",__LINE__+5);
                                                string str(valERROR);
                                                message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            temp = gsl_vector_subvector(vectorin,tendprev,gsl_vector_get(*lb,0));
                                            if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                            {
                                                sprintf(valERROR,"%d",__LINE__-2);
                                                string str(valERROR);
                                                message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            
                                            // Sum all the elements of input
                                            if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                            {
                                                message = "Cannot run gsl_vector_Sumsubvector routine when no pulse-free interval before pulse & last pulse in row";
                                                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                            }
                                            if (findMeanSigma (input, &mean, &sigma))
                                            {
                                                message = "Cannot run findMeanSigma in getB";
                                                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                            }
                                            gsl_vector_free(input); input = 0;
                                            
                                            break;
                                        }
                                        else if ((vectorin->size-tendprev < gsl_vector_get(*lb,0)) && (vectorin->size-tendprev > 1))
                                        {
                                            if ((input = gsl_vector_alloc(vectorin->size-tendprev-1)) == 0)
                                            {
                                                sprintf(valERROR,"%d",__LINE__-2);
                                                string str(valERROR);
                                                message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                            }
                                            
                                            if ((tendprev+1 < 0) || (tendprev+1 > vectorin->size-2)
                                                || (vectorin->size-tendprev-1 < 1))
                                            {
                                                sprintf(valERROR,"%d",__LINE__+5);
                                                string str(valERROR);
                                                message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            temp = gsl_vector_subvector(vectorin,tendprev+1,vectorin->size-tendprev-1);
                                            if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                            {
                                                sprintf(valERROR,"%d",__LINE__-2);
                                                string str(valERROR);
                                                message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            if (0 >(int)((*lb)->size-1))
                                            {
                                                sprintf(valERROR,"%d",__LINE__+5);
                                                string str(valERROR);
                                                message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                                                str.clear();
                                                EP_PRINT_ERROR(message,EPFAIL);
                                            }
                                            gsl_vector_set(*lb,0,vectorin->size-tendprev-1);
                                            
                                            // Sum all the elements of input
                                            if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                            {
                                                message = "Cannot run gsl_vector_Sumsubvector routine when no pulse-free interval before pulse & last pulse in row";
                                                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                            }
                                            if (findMeanSigma (input, &mean, &sigma))
                                            {
                                                message = "Cannot run findMeanSigma in getB";
                                                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                            }
                                            gsl_vector_free(input); input = 0;
                                            
                                            break;
                                        }
                                    }
                                }//for 0 to N
                            }
                        }
                    }
                }
            }// end of the first pulse scope
            else    // Not first pulse into a record
                /*             Current pulse
                      /\          //\\     /\       /\
                 (1) /  \  (2)   //  \\(3)/  \ (4) /  \    (5)
                 ----    --------      ---    -----    ----------*/
            {	
                
                tendprev = gsl_vector_get(tstart,i-1)+sizepulse-1;
                if (gsl_vector_get(tstart,i)-tendprev >= gsl_vector_get(*lb,i))
                    // tstart_(i)-tend_(i-1)>=lb => Sum lb samples
                    // length_(2)>=lb
                {
                    if ((input = gsl_vector_alloc(gsl_vector_get(*lb,i))) == 0)
                    {
                        sprintf(valERROR,"%d",__LINE__-2);
                        string str(valERROR);
                        message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                    }
                    
                    if ((gsl_vector_get(tstart,i)-gsl_vector_get(*lb,i) < 0) || (gsl_vector_get(tstart,i)-gsl_vector_get(*lb,i) > vectorin->size-2)
                        || (gsl_vector_get(*lb,i) < 1) || (gsl_vector_get(*lb,i) > vectorin->size-(gsl_vector_get(tstart,i)-gsl_vector_get(*lb,i))))
                    {
                        sprintf(valERROR,"%d",__LINE__+5);
                        string str(valERROR);
                        message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    temp = gsl_vector_subvector(vectorin,gsl_vector_get(tstart,i)-gsl_vector_get(*lb,i),gsl_vector_get(*lb,i));
                    if (gsl_vector_memcpy(input, &temp.vector) != 0)
                    {
                        sprintf(valERROR,"%d",__LINE__-2);
                        string str(valERROR);
                        message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    
                    // Sum all the elements of input
                    if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                    {
                        message = "Cannot run gsl_vector_Sumsubvector routine length_(2)>=lb";
                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                    }
                    if (findMeanSigma (input, &mean, &sigma))
                    {
                        message = "Cannot run findMeanSigma in getB";
                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                    }
                    gsl_vector_free(input); input = 0;
                }
                else if ((gsl_vector_get(tstart,i)-tendprev<gsl_vector_get(*lb,i)) && (gsl_vector_get(tstart,i)-tendprev>1))
                    // 0<tstart_(i)-tend_(i-1)<lb => Sum the available number of samples (although the available number of samples was lower than lb)
                    // 0<length_(2)<lb
                {
                    if ((input = gsl_vector_alloc(gsl_vector_get(tstart,i)-tendprev-1)) == 0)
                    {
                        sprintf(valERROR,"%d",__LINE__-2);
                        string str(valERROR);
                        message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                    }
                    
                    if ((tendprev+1 < 0) || (tendprev+1 > vectorin->size-2)
                        || (gsl_vector_get(tstart,i)-tendprev-1 < 1) || (gsl_vector_get(tstart,i)-tendprev-1 > vectorin->size-(tendprev+1)))
                    {
                        sprintf(valERROR,"%d",__LINE__+5);
                        string str(valERROR);
                        message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    temp = gsl_vector_subvector(vectorin,tendprev+1,gsl_vector_get(tstart,i)-tendprev-1);
                    if (gsl_vector_memcpy(input, &temp.vector) != 0)
                    {
                        sprintf(valERROR,"%d",__LINE__-2);
                        string str(valERROR);
                        message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    
                    // Sum all the elements of input
                    if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                    {
                        message = "Cannot run gsl_vector_Sumsubvector routine when 0<length_(2)<lb";
                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                    }
                    if ((i < 0) || (i >(int)((*lb)->size-1)))
                    {
                        sprintf(valERROR,"%d",__LINE__+5);
                        string str(valERROR);
                        message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    gsl_vector_set(*lb,i,gsl_vector_get(tstart,i)-tendprev-1);
                    if (findMeanSigma (input, &mean, &sigma))
                    {
                        message = "Cannot run findMeanSigma in getB";
                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                    }
                    gsl_vector_free(input); input = 0;
                }
                else	// If there is not a pulse-free interval before the pulse, it is looked for it after the current pulse
                {
                    for (int j=i;j<nPulses;j++)	// From the current pulse
                        // (3),(4) and (5) are analyzed
                        // When 0<length_(j)<lb => 'break' => Out of the 'for' loop
                    {
                        tendprev = gsl_vector_get(tstart,j)+sizepulse-1;
                        if (tendprev >= vectorin->size)
                        {
                            tendprev = vectorin->size-1;
                        }
                        if ((j < nPulses-1) && (gsl_vector_get(tstart,j+1)-tendprev > 0)) // Not last pulse into a row=event
                        {
                            if (gsl_vector_get(tstart,j+1)-tendprev >= gsl_vector_get(*lb,i))
                            {
                                if ((input = gsl_vector_alloc(gsl_vector_get(*lb,i))) == 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                }
                                
                                if ((gsl_vector_get(tstart,j+1)-gsl_vector_get(*lb,i) < 0) || (gsl_vector_get(tstart,j+1)-gsl_vector_get(*lb,i) > vectorin->size-2)
                                    || (gsl_vector_get(*lb,i) < 1) || (gsl_vector_get(*lb,i) > vectorin->size-(gsl_vector_get(tstart,j+1)-gsl_vector_get(*lb,i))))
                                {
                                    sprintf(valERROR,"%d",__LINE__+5);
                                    string str(valERROR);
                                    message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                temp = gsl_vector_subvector(vectorin,gsl_vector_get(tstart,j+1)-gsl_vector_get(*lb,i),gsl_vector_get(*lb,i));
                                if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                
                                // Sum all the elements of input
                                if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                {
                                    message = "Cannot run gsl_vector_Sumsubvector routine when no first pulse in row & tstart-tendprev >= lb";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                if (findMeanSigma (input, &mean, &sigma))
                                {
                                    message = "Cannot run findMeanSigma in getB";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                gsl_vector_free(input); input = 0;
                                
                                break;
                            }
                            else if ((gsl_vector_get(tstart,j+1)-tendprev < gsl_vector_get(*lb,i)) && ((gsl_vector_get(tstart,j+1)-tendprev>1)))
                            {
                                if ((input = gsl_vector_alloc(gsl_vector_get(tstart,j+1)-tendprev-1)) == 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                }
                                
                                if ((tendprev+1 < 0) || (tendprev+1 > vectorin->size-2)
                                    || (gsl_vector_get(tstart,j+1)-tendprev-1 < 1) || (gsl_vector_get(tstart,j+1)-tendprev-1 > vectorin->size-(tendprev+1)))
                                {
                                    sprintf(valERROR,"%d",__LINE__+5);
                                    string str(valERROR);
                                    message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                temp = gsl_vector_subvector(vectorin,tendprev+1,gsl_vector_get(tstart,j+1)-tendprev-1);
                                if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                
                                // Sum all the elements of input
                                if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                {
                                    message = "Cannot run gsl_vector_Sumsubvector routine when no first pulse in row & tstart-tendprev < lb";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                if ((i < 0) || (i >(int)((*lb)->size-1)))
                                {
                                    sprintf(valERROR,"%d",__LINE__+5);
                                    string str(valERROR);
                                    message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                gsl_vector_set(*lb,i,gsl_vector_get(tstart,j+1)-tendprev-1);
                                if (findMeanSigma (input, &mean, &sigma))
                                {
                                    message = "Cannot run findMeanSigma in getB";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                gsl_vector_free(input); input = 0;
                                
                                break;
                            }
                        }
                        
                        if (j == nPulses-1)	// Last pulse into the record
                            // (5) is analyzed
                        {
                            if (vectorin->size-tendprev >= gsl_vector_get(*lb,i))
                            {
                                if ((input = gsl_vector_alloc(gsl_vector_get(*lb,i))) == 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                }
                                
                                //if ((tendprev < 0) || (tendprev > vectorin->size-2)                                                                   || (gsl_vector_get(*lb,i) < 1) || (gsl_vector_get(*lb,i) > vectorin->size-tendprev))
                                if ((tendprev < 0) || (gsl_vector_get(*lb,i) < 1) || (gsl_vector_get(*lb,i) > vectorin->size-tendprev))
                                {
                                    sprintf(valERROR,"%d",__LINE__+5);
                                    string str(valERROR);
                                    message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                temp = gsl_vector_subvector(vectorin,tendprev,gsl_vector_get(*lb,i));
                                if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                
                                // Sum all the elements of input
                                if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                {
                                    message = "Cannot run gsl_vector_Sumsubvector routine when no pulse-free interval before pulse & last pulse in row";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                if (findMeanSigma (input, &mean, &sigma))
                                {
                                    message = "Cannot run findMeanSigma in getB";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                gsl_vector_free(input); input = 0;
                                
                                break;
                            }
                            else if ((vectorin->size-tendprev < gsl_vector_get(*lb,i)) && (vectorin->size-tendprev > 1))
                            {
                                if ((input = gsl_vector_alloc(vectorin->size-tendprev-1)) == 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                }
                                
                                //if ((tendprev+1 < 0) || (tendprev+1 > vectorin->size-2)                                                                    || (vectorin->size-tendprev-1 < 1))
                                if ((tendprev+1 < 0) || (vectorin->size-tendprev-1 < 1))
                                {
                                    sprintf(valERROR,"%d",__LINE__+5);
                                    string str(valERROR);
                                    message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                temp = gsl_vector_subvector(vectorin,tendprev+1,vectorin->size-tendprev-1);
                                if (gsl_vector_memcpy(input, &temp.vector) != 0)
                                {
                                    sprintf(valERROR,"%d",__LINE__-2);
                                    string str(valERROR);
                                    message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                if ((i < 0) || (i >(int)((*lb)->size-1)))
                                {
                                    sprintf(valERROR,"%d",__LINE__+5);
                                    string str(valERROR);
                                    message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                gsl_vector_set(*lb,i,vectorin->size-tendprev-1);
                                
                                // Sum all the elements of input
                                if (gsl_vector_Sumsubvector(input,0,input->size,&Baux))
                                {
                                    message = "Cannot run gsl_vector_Sumsubvector routine when no pulse-free interval before pulse & last pulse in row";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                if (findMeanSigma (input, &mean, &sigma))
                                {
                                    message = "Cannot run findMeanSigma in getB";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }
                                gsl_vector_free(input); input = 0;
                                
                                break;
                            }
                            else if ((vectorin->size-tendprev < gsl_vector_get(*lb,i)) && (vectorin->size-tendprev <= 1))
                            {
                                if ((i < 0) || (i >(int)((*lb)->size-1)))
                                {
                                    sprintf(valERROR,"%d",__LINE__+5);
                                    string str(valERROR);
                                    message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                                    str.clear();
                                    EP_PRINT_ERROR(message,EPFAIL);
                                }
                                gsl_vector_set(*lb,i,gsl_vector_get(*lb,i-1));
                                
                                break;
                            }
                        }
                    }
                }
            }
            
            if ((i < 0) || (i >(int)((*B)->size-1)))
            {
                sprintf(valERROR,"%d",__LINE__+5);
                string str(valERROR);
                message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                str.clear();
                EP_PRINT_ERROR(message,EPFAIL);
            }
            gsl_vector_set(*B,i,Baux);
            gsl_vector_set(*rmsB,i,sigma);
        }//for
    }
    
    message.clear();
        
	return(EPOK);
}
/*xxxx end of SECTION 5 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 6 ************************************************************
* getPulseHeight function: This function estimates the pulse height of a pulse using a running sum (RS) filter.
*                 It extracts from the input record, vectorin, the pulse whose pulse height is to be estimated
*                 using 'RS_filter'.
*
* - Declare variables
* - Extract from the record the pulse to be analyzed
* - Apply the running sum filter
*
* Parameters:
* - vectorin: Input record (not filtered)
* - tstart: Starting sample of the pulse to be analyzed
* - tstartnext: Starting sample of the next pulse (if any)
* - lastPulse: Flag indicating if this is the last pulse in the record or the only pulse (1 = yes, 0 = no)
* - lrs: Running sum length (equal to the 'Lrs' global_variable)
* - lb: Baseline averaging length for current pulse
* - B: Sum of 'Lb' digitized samples of a pulse-free interval generally located immediately before each pulse
* - sizepulse: Pulse length (samples) ('PulseLength')
* - pulseheight: Estimated pulse height of the pulse (output)
****************************************/
int getPulseHeight(gsl_vector *vectorin, double tstart, double tstartnext, int lastPulse, double lrs, double lb, double B, int sizepulse, double *pulseheight)
{
	string message = "";
	char valERROR[256];

	// Declare variables
	long tend;	// Ending time of the pulse
	double ph;	// Pulse height
	
	// Auxiliary variables
	gsl_vector *input;	// Segment of 'vectorin' where is the pulse
	gsl_vector_view temp;	// In order to handle with gsl_vector_view (subvectors)

	// Extracting from the record the pulse whose pulse height is going to be estimated
	if (lastPulse == 1)
	{
		tend = tstart+sizepulse-1;
		if (tend >= (int)(vectorin->size))	// Truncated pulses at the end of the record
		{
			tend = vectorin->size-1;
		}
	}
	else
	{
		tend = tstartnext-1;
	}

	if (vectorin->size-tstart-(vectorin->size-tend) <= 0)
	{
		*pulseheight = -999;
	}
	else
	{
		// It is not necessary to check allocation bacuse 'vectorin->size-tstart-(vectorin->size-tend)' has been checked previously
		input = gsl_vector_alloc(vectorin->size-tstart-(vectorin->size-tend));	// Only the pulse
		temp = gsl_vector_subvector(vectorin,tstart,input->size);
		if (gsl_vector_memcpy(input, &temp.vector) != 0)
		{
			sprintf(valERROR,"%d",__LINE__-2);
			string str(valERROR);
			message = "Copying vectors of different length in line " + str + " (" + __FILE__ + ")";
            str.clear();
			EP_PRINT_ERROR(message,EPFAIL);
		}

		// Apply the running sum filter
		if (RS_filter (input, lrs, lb, B, &ph))
		{
			message = "Cannot run RS_filter routine when size-tstart>size-tend";
			EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
		}
		*pulseheight = ph;

		gsl_vector_free(input); input = 0;
	}

	message.clear();
    
	return(EPOK);
}
/*xxxx end of SECTION 6 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 7 ************************************************************
* RS_filter function: This function uses the running sum filter to find the pulse height.
*                     It always works in time domain.
*
* A running sum filter, RS, is the sum of lrs digitized data samples. It is continuously updated upon the arrival of
* new data points. Simultaneously a baseline filter, B, is the sum of lb digitized data samples from a pulse-free interval.
*
* The algorithm looks for the time when RS/lrs reaches its maximum. At that time RS is stored as RS_max, and the baseline
* is scaled with lrs, Bp (Bp=B*lrs/lb). Then, the pulse height related to the pulse pseudoenergy is given by:
*
*                     RS_max-Bp
*    Pulse height = -------------
*                        lrs
*
* Parameters:
* - vector: Unfiltered pulse (extracted from the record in 'getPulseHeight')
* - lrs: Running sum length (samples)
* - lb: Baseline averaging length (samples)
* - B: In general, sum of the lb digitized samples from a pulse-free interval immediately before the current pulse
* - pulseheight: Pulse height of the pulse
*****************************************/
int RS_filter (gsl_vector *vector, double lrs, double lb, double B, double *pulseheight)
{
	string message = "";

	// Declare variables
	double Rs;		// Sum of lrs digitized data samples
	double Rs_max = -1e20;	// Rs is continuously updated upon the arrival of a new data point if the new value is
	                        // higher than the old one
	double Bp;

	if (vector->size<lrs)
	{
		if (gsl_vector_Sumsubvector(vector,0,vector->size,&Rs))
		{
			message = "Cannot run gsl_vector_Sumsubvector routine when size<lrs";
			EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
		}
		if (Rs > Rs_max)	Rs_max = Rs;
	}
	else
	{
		for (int i=0;i<(int)(vector->size);i++)
		{
			if (i+lrs > vector->size)	break;
			if (gsl_vector_Sumsubvector(vector,i,lrs,&Rs))
			{
				message = "Cannot run gsl_vector_Sumsubvector routine when size>lrs in iteration i=" + i;
				EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
			}
			if (Rs > Rs_max)	{Rs_max = Rs;}
		}
	}

	Bp = B*lrs/lb;
	*pulseheight = (Rs_max-Bp)/lrs;
    
    message.clear();

	return EPOK;
}
/*xxxx end of SECTION 7 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 8 ************************************************************
* find_model_energies function: This function uses 'energy' in order to choose the proper pulse template (pulse_templates_B0)
*                               of the calibration library.
*
* In general, it finds the two energies which straddle 'energy' in the calibration library and interpolates ('interpolate_model')
*   - If 'energy' is lower than the lowest energy in the library => The model with the lowest energy in the library is chosen
*   - If 'energy' is higher than the highest energy in the library => The model with the highest energy in the library is chosen
*
* Parameters:
* - energy: Energy of the pulse whose pulse template is being sought
* - reconstruct_init: Member of ReconstructInitSIRENA structure to initialize the reconstruction parameters (pointer and values). 
*                     In particular, this function uses the energies of the models ('energies') and their templates ('pulse_templates'), the number
*                     of templates in the library ('ntemplates'), the template duration ('template_duration') and the 'pulse_templates_B0'.
* - modelFound: Found template of the pulse whose energy is 'energy'
****************************************/
int find_model_energies(double energy, ReconstructInitSIRENA *reconstruct_init,gsl_vector **modelFound)
{
	string message = "";
	char valERROR[256];
	
    int allocation_value = 0;
    if ((int)((*modelFound)->size) <= reconstruct_init->library_collection->pulse_templates[0].template_duration)
    {
        allocation_value = reconstruct_init->library_collection->pulse_templates[0].template_duration;
    }
    if (allocation_value <= 0)
    {
        sprintf(valERROR,"%d",__LINE__+6);
        string str(valERROR);
        message = "Allocating with <= 0 size in line " + str + " (" + __FILE__ + ")";
        str.clear();
        EP_PRINT_ERROR(message,EPFAIL);
    }
    gsl_vector *modelFound_aux = gsl_vector_alloc(allocation_value);
    gsl_vector_set_all(modelFound_aux,0.0);

	long nummodels = reconstruct_init->library_collection->ntemplates;

	if (energy < gsl_vector_get(reconstruct_init->library_collection->energies,0))
	{
        gsl_vector_memcpy(modelFound_aux,reconstruct_init->library_collection->pulse_templates_B0[0].ptemplate);
        gsl_vector_scale(modelFound_aux,energy/gsl_vector_get(reconstruct_init->library_collection->energies,0));
    }
	else if (energy > gsl_vector_get(reconstruct_init->library_collection->energies,nummodels-1))
	{
        gsl_vector_memcpy(modelFound_aux,reconstruct_init->library_collection->pulse_templates_B0[nummodels-1].ptemplate);
        gsl_vector_scale(modelFound_aux,energy/gsl_vector_get(reconstruct_init->library_collection->energies,nummodels-1));
    }
	else
	{
		for (int i=0;i<nummodels-1;i++)
		{
			if (fabs(energy-gsl_vector_get(reconstruct_init->library_collection->energies,i))<1e-6)
			{
                gsl_vector_memcpy(modelFound_aux,reconstruct_init->library_collection->pulse_templates_B0[i].ptemplate);

				gsl_vector_scale(modelFound_aux,energy/gsl_vector_get(reconstruct_init->library_collection->energies,i));

				break;
			}
			else if ((energy > gsl_vector_get(reconstruct_init->library_collection->energies,i)) && (energy < gsl_vector_get(reconstruct_init->library_collection->energies,i+1)))
			{
				// Interpolate between the two corresponding rows in "models"
				// It is not necessary to check the allocation because the same kind of allocation has been checked previously
				gsl_vector *modelAux;
				modelAux = gsl_vector_alloc(reconstruct_init->library_collection->pulse_templates[0].template_duration);

				gsl_vector_set_zero(modelAux);

                if (interpolate_model(&modelAux,energy,reconstruct_init->library_collection->pulse_templates_B0[i].ptemplate,gsl_vector_get(reconstruct_init->library_collection->energies,i),
                    reconstruct_init->library_collection->pulse_templates_B0[i+1].ptemplate,gsl_vector_get(reconstruct_init->library_collection->energies,i+1)))
                {
                    message = "Cannot run interpolate_model with two rows in models";
                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                }

				gsl_vector_memcpy(modelFound_aux,modelAux);
				gsl_vector_free(modelAux); modelAux = 0;

				break;
			}
		}
	}

	gsl_vector_view temp;
	temp = gsl_vector_subvector(modelFound_aux,0,(*modelFound)->size);
	gsl_vector_memcpy(*modelFound,&temp.vector);

	gsl_vector_free(modelFound_aux); modelFound_aux = 0;
    
    message.clear();

    return(EPOK);
}
/*xxxx end of SECTION 8 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION xx ************************************************************
* find_model_maxDERS function: This function uses the maximum of the derivative of the filtered pulse (maxDER) in order to choose the proper
*                              pulse template (pulse_templates_filder) of the calibration library.
*
* In general, it finds the two maxDER which straddle 'maxDER' in the calibration library and interpolates ('interpolate_model'):
*   - If maxDER is lower than the lowest maxDER in the library => The model with the lowest maxDER in the library is chosen
*   - If maxDER is higher than the highest maxDER in the library => The model with the highest maxDER in the library is chosen
*
* Parameters:
* - maxDER: Maximum of the derivative of the filtered pulse whose pulse template is being sought
* - reconstruct_init: Member of 'ReconstructInitSIRENA' structure to initialize the reconstruction parameters (pointer and values). 
*                     In particular, this function uses the number of templates in the library ('ntemplates'), the template duration ('template_duration'), 
*                     the filtered and differentiated templates ('pulse_templates_filder') and the 'maxDERs' of the templates
* - modelFound: Found template of the pulse whose maximum of the derivative of the filtered version is 'maxDER'
****************************************/
int find_model_maxDERs(double maxDER, ReconstructInitSIRENA *reconstruct_init, gsl_vector **modelFound)
{
	string message = "";

	long nummodels = reconstruct_init->library_collection->ntemplates;
        
    gsl_vector_view temp;

	if (maxDER < gsl_vector_get(reconstruct_init->library_collection->maxDERs,0))
	{
        temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[0].ptemplate,0,(*modelFound)->size);
        gsl_vector_memcpy(*modelFound,&temp.vector);
		gsl_vector_scale(*modelFound,maxDER/gsl_vector_max(*modelFound));
	}
	else if (maxDER > gsl_vector_get(reconstruct_init->library_collection->maxDERs,nummodels-1))
	{
        temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[nummodels-1].ptemplate,0,(*modelFound)->size);
        gsl_vector_memcpy(*modelFound,&temp.vector);
		gsl_vector_scale(*modelFound,maxDER/gsl_vector_max(*modelFound));
	}
	else
	{
		for (int i=0;i<nummodels-1;i++)
		{
			if (fabs(maxDER-gsl_vector_get(reconstruct_init->library_collection->maxDERs,i))<1e-6)
			{
                temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[i].ptemplate,0,(*modelFound)->size);
                gsl_vector_memcpy(*modelFound,&temp.vector);
                gsl_vector_scale(*modelFound,maxDER/gsl_vector_max(*modelFound));

				break;
			}
			else if ((maxDER > gsl_vector_get(reconstruct_init->library_collection->maxDERs,i)) && (maxDER < gsl_vector_get(reconstruct_init->library_collection->maxDERs,i+1)))
			{
				// Interpolate between the two corresponding rows in "models"
                                
                gsl_vector *modelA = gsl_vector_alloc((*modelFound)->size);
                gsl_vector *modelB = gsl_vector_alloc((*modelFound)->size);
                gsl_vector_set_zero(*modelFound);
                temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[i].ptemplate,0,(*modelFound)->size);
                gsl_vector_memcpy(modelA,&temp.vector);
                temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[i+1].ptemplate,0,(*modelFound)->size);
                gsl_vector_memcpy(modelB,&temp.vector);

                if (interpolate_model(modelFound,maxDER,modelA,gsl_vector_get(reconstruct_init->library_collection->maxDERs,i),modelB,gsl_vector_get(reconstruct_init->library_collection->maxDERs,i+1)))
				{
					message = "Cannot run interpolate_model with two rows in models";
					EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
				}
				
				gsl_vector_free(modelA); modelA = 0;
                gsl_vector_free(modelB); modelB = 0;

				break;
			}
		}
	}
	
	message.clear();

    return(EPOK);
}
/*xxxx end of SECTION xx xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 9 ************************************************************
* find_model_samp1DERS function: This function uses the 1st sample of the derivative of the filtered pulse (samp1DER) in order to choose the proper
*                              pulse template (pulse_templates_filder) of the calibration library.
*
* It finds the two samp1DER closer in the calibration library and interpolates ('interpolate_model')
*   - If samp1DER is lower than the lower samp1DER in the pulse models library => The model with
*     a lower samp1DER in the pulse models library is chosen
*   - If samp1DER is higher than the higher samp1DER in the pulse models library => The model with
*     a higher samp1DER in the pulse models library is chosen
*
* Parameters:
* - samp1DER: 1st sample of the derivative of the filtered pulse whose pulse template is looking for
* - reconstruct_init: Member of 'ReconstructInitSIRENA' structure to initialize the reconstruction parameters (pointer and values). 
*                     In particular, this function uses the 1st samples of the derivative of the models ('samp1DERs'), the filter and differentiated 
*                     templates ('pulse_templates_filder'), the number of templates in the library ('ntemplates') and the template duration ('template_duration').
* - modelFound: Found template of the pulse whose 1st sample of the derivative of the filtered pulse is 'samp1DER'
****************************************/
int find_model_samp1DERs(double samp1DER, ReconstructInitSIRENA *reconstruct_init, gsl_vector **modelFound)
{
	string message = "";
	
	long nummodels = reconstruct_init->library_collection->ntemplates;
        
        gsl_vector_view temp;

	if (samp1DER < gsl_vector_get(reconstruct_init->library_collection->samp1DERs,0))
	{
                temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[0].ptemplate,0,(*modelFound)->size);
                gsl_vector_memcpy(*modelFound,&temp.vector);
                gsl_vector_scale(*modelFound,samp1DER/gsl_vector_get(*modelFound,0));
	}
	else if (samp1DER > gsl_vector_get(reconstruct_init->library_collection->samp1DERs,nummodels-1))
	{
                temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[nummodels-1].ptemplate,0,(*modelFound)->size);
                gsl_vector_memcpy(*modelFound,&temp.vector);
                gsl_vector_scale(*modelFound,samp1DER/gsl_vector_get(*modelFound,0));  ///Error when scaling with 'gsl_vector_get(modelFound_aux,nummodels-1)'
	}
	else
    {
        for (int i=0;i<nummodels-1;i++)
        {
            if ((samp1DER >= gsl_vector_get(reconstruct_init->library_collection->samp1DERs,i)) && (samp1DER < gsl_vector_get(reconstruct_init->library_collection->samp1DERs,i+1)))
            {
                // Interpolate between the two corresponding rows in "models"
                gsl_vector *modelA = gsl_vector_alloc((*modelFound)->size);
                gsl_vector *modelB = gsl_vector_alloc((*modelFound)->size);
                gsl_vector_set_zero(*modelFound);
                temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[i].ptemplate,0,(*modelFound)->size);
                gsl_vector_memcpy(modelA,&temp.vector);
                temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[i+1].ptemplate,0,(*modelFound)->size);
                gsl_vector_memcpy(modelB,&temp.vector);

                if (interpolate_model(modelFound,samp1DER,modelA,gsl_vector_get(reconstruct_init->library_collection->samp1DERs,i),modelB,gsl_vector_get(reconstruct_init->library_collection->samp1DERs,i+1)))
                {
                    message = "Cannot run interpolate_model with two rows in models";
                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                }
                gsl_vector_free(modelA); modelA = 0;
                gsl_vector_free(modelB); modelB = 0;


                break;
            }
        }
    }
	
	message.clear();
    
    return(EPOK);
}
/*xxxx end of SECTION 9 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 10 ************************************************************
* interpolate_model: This function interpolates the pulse model p(t,E) between two models from the pulse models library,
*                    p(t,E1) and p(t,E2), where E1<E<E2.
*
* According to the interpolation weighted method:
*
           E2-E           E-E1
* p(t,E)=-------p(t,E1)+-------p(t,E2)
*          E2-E1          E2-E1
*
* Parameters:
* - modelFound: Interpolated model for the pulse with parameter p_model (output)
* - p_model: Parameter (energy or maxDER) of the pulse for which the model is being interpolated
* - modelIn1: Model of the pulse with parameter immediately lower than p_model in the library FITS file
* - p_modelIn1: Parameter value immediately lower than p_model in the library FITS file
* - modelIn2: Model of the pulse with parameter immediately greater than p_model in the library FITS file
* - p_modelIn2: Parameter value immediately greater than p_model in the library FITS file
****************************************/
int interpolate_model(gsl_vector **modelFound, double p_model, gsl_vector *modelIn1, double p_modelIn1, gsl_vector *modelIn2, double p_modelIn2)
{
	// Declare variables
	double factor1, factor2;
	
	// It is not necessary to check the allocation because 'modelIn1' and 'modelIn2' sizes must already be > 0
	gsl_vector *modelIn1Aux = gsl_vector_alloc(modelIn1->size);
	gsl_vector *modelIn2Aux = gsl_vector_alloc(modelIn2->size);
	gsl_vector_memcpy(modelIn1Aux,modelIn1);
	gsl_vector_memcpy(modelIn2Aux,modelIn2);

	// Method 1: The simplest method
	/*gsl_vector_add(*modelFound,modelIn1);
	gsl_vector_add(*modelFound,modelIn2);
	gsl_vector_scale(*modelFound,0.5);*/

	// Method 2: A bit more intelligent averaging
	factor1 = (p_modelIn2-p_model)/(p_modelIn2-p_modelIn1);
	factor2 = (p_model-p_modelIn1)/(p_modelIn2-p_modelIn1);
	gsl_vector_scale(modelIn1Aux,factor1);
	gsl_vector_scale(modelIn2Aux,factor2);
        gsl_vector_memcpy(*modelFound,modelIn1Aux);
	gsl_vector_add(*modelFound,modelIn2Aux);
	
	gsl_vector_free(modelIn1Aux); modelIn1Aux = 0;
	gsl_vector_free(modelIn2Aux); modelIn2Aux = 0;

    return(EPOK);
}
/*xxxx end of SECTION 10 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 11 ************************************************************
* findPulsesCAL: This function finds the pulses in a record (in CALibration mode) by using the function 'findTstartCAL'
*
* - Declare variables
* - Find pulses (call 'findTstartCAL')
* - If at least a pulse is found:
* 	- Compute the pulse height of each detected pulse (used to build the pulse templates library)
* - Free allocated GSL vectors
*
* Parameters:
* - vectorin: Not filtered record
* - vectorinDER: Derivative of the low-pass filtered 'vectorin'
* - tstart: Starting time of the detected pulses in the record (samples)
* - quality: Quality of the detected pulses in the record
* - pulseheight: Pulse height of the detected pulses in the record
* - maxDERgsl: Maximum of the derivative of the detected low-pass filtered pulses in the record
* - nPulses: Number of detected pulses
* - threshold: Threshold used to detect pulses
* - scalefactor: Scale factor used to compute the LPF box-car length
* - samplingRate: Sampling rate
* - samplesup: Number of consecutive samples above the threshold required to identify a pulse
* - nsgms: Number of sigmas used to set the threshold
* - lb: Vector containing the baseline averaging length used for each pulse
* - lrs: Running sum length (equal to the global_variable 'Lrs' )
* - reconstruct_init: Structure that initializes the reconstruction parameters (pointer and values)
*                     This function uses 'maxPulsesPerRecord' and 'pulse_length' (and 'findTstartCAL' uses 'tstartPulse1', 'tstartPulse2' and 'tstartPulse3')
* - stopCriteriamkc: Stop criterion used in 'medianKappaClipping' (%)
* - kappamkc: Kappa value used in 'medianKappaClipping'
****************************************/
int findPulsesCAL(
	gsl_vector *vectorin,
	gsl_vector *vectorinDER,
	gsl_vector **tstart,
	gsl_vector **quality,
	gsl_vector **pulseheight,
	gsl_vector **maxDERgsl,

	int *nPulses,
	double threshold,

	double scalefactor,
	double samplingRate,

	int samplesUp,
    double nsgms,

	double lb,
	double lrs,

	ReconstructInitSIRENA *reconstruct_init,

	double stopcriteriamkc,
	double kappamkc)
{
	string message = "";

	//double thresholdmediankappa;		// Threshold to look for pulses in the first derivative

	gsl_vector_set_zero(*quality);
	gsl_vector_set_zero(*pulseheight);	// Pulse height of the single pulses

    // Establish the threshold
    /*if ((*threshold) == -999.0)
    {
        if (medianKappaClipping (vectorinDER, kappamkc, stopcriteriamkc, nsgms, (int)(pi*samplingRate*scalefactor), &thresholdmediankappa))
        {
            message = "Cannot run medianKappaClipping looking for single pulses";
            EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
        }
        *threshold = thresholdmediankappa;
    }
    else
        thresholdmediankappa = *threshold;*/
    //thresholdmediankappa = *threshold;

    /*cout<<"threshold: "<<*threshold<<endl;
    cout<<"DERIVATIVE:"<<endl;
	for (int i=990;i<1010;i++)
    {
        cout<<i<<" "<<gsl_vector_get(vectorinDER,i)<<endl;
    }*/

    //cout<<"threshold: "<<threshold<<endl;
        
    // Find pulses
	//if (findTstartCAL (reconstruct_init->maxPulsesPerRecord, vectorinDER, thresholdmediankappa, samplesUp, reconstruct_init, nPulses, tstart, quality, maxDERgsl))
	if (findTstartCAL (reconstruct_init->maxPulsesPerRecord, vectorinDER, threshold, samplesUp, reconstruct_init, nPulses, tstart, quality, maxDERgsl))
	{
		message = "Cannot run findTstartCAL";
		EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
	}

	if (*nPulses != 0)
	{
		// It is not necessary to check the allocation because 'reconstruct_init->maxPulsesPerRecord'='EventListSize'(input parameter) must already be > 0
		gsl_vector *Lbgsl = gsl_vector_alloc(reconstruct_init->maxPulsesPerRecord);	// If there is no free-pulses segments longer than Lb=>
		gsl_vector_set_all(Lbgsl,lb);                                  			// segments shorter than Lb will be used and its length (< Lb)
		                                                               			// must be used instead Lb in RS_filter
		gsl_vector *Bgsl;
        gsl_vector *sigmagsl;

		if (getB(vectorin, *tstart, *nPulses, &Lbgsl, reconstruct_init->pulse_length, &Bgsl, &sigmagsl))
		{
			message = "Cannot run getB";
			EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
		}
		double energyaux = gsl_vector_get(*pulseheight,0);
		for (int i=0;i<*nPulses;i++)
		{
			if (i != *nPulses-1)	// Not last pulse in the record
			{
				if (getPulseHeight(vectorin, gsl_vector_get(*tstart,i), gsl_vector_get(*tstart,i+1), 0, lrs, gsl_vector_get(Lbgsl,i), gsl_vector_get(Bgsl,i), reconstruct_init->pulse_length, &energyaux))
				{
					message = "Cannot run getPulseHeight routine when pulse i=" + boost::lexical_cast<std::string>(i) + " is not the last pulse";
					EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
				}
			}
			else
			{
				// 'gsl_vector_get(*tstart,i+1)' is always 0 ('tstart' has 'maxPulsesPerRecord' size but only the fisrt 'nPulses' elements are filled with correct values)
				// In spite of 'gsl_vector_get(*tstart,i+1)' = 0, 'getPulseHeight' knows how to work with the last pulse
				if (getPulseHeight(vectorin, gsl_vector_get(*tstart,i), gsl_vector_get(*tstart,i+1), 1, lrs, gsl_vector_get(Lbgsl,i), gsl_vector_get(Bgsl,i), reconstruct_init->pulse_length, &energyaux))
				{
					message = "Cannot run getPulseHeight routine when pulse i=" + boost::lexical_cast<std::string>(i) + " is the last pulse";
					EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
				}
			}
			gsl_vector_set(*pulseheight,i,energyaux);
		}

		gsl_vector_free(Lbgsl); Lbgsl = 0;
		gsl_vector_free(Bgsl); Bgsl = 0;
        gsl_vector_free(sigmagsl); sigmagsl = 0;
	}
	
	message.clear();
	
	return(EPOK);
}
/*xxxx end of SECTION 11 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 12 ************************************************************
* findTstartCAL function: This function finds the starting times of the detected pulses in the input vector (first derivative of the filtered record)
*
* The function scans all values of the derivative (after low-pass filtering) until it finds nSamplesUp consecutive values above the threshold (more than one sample is * required due to noise). To search for additional pulses, it then looks for nSamplesUp consecutive values below the threshold before resuming the scan.
*
* - Declare variables
* - Allocate GSL vectors
* - Detect tstarts of pulses:
* 	- If der_i>threshold and foundPulse=false, it looks for nSamplesUp consecutive samples above the threshold
*       - If not found, continue scanning for the next pulse crossing
*	    - If found, a pulse is detected (truncated if it occurs at the beginning)
*	- If der_i>threshold and foundPulse=true, it looks for a sample below the threshold
*   	- If not found, continue scanning for a sample below the threshold
*       - If found, look for nSamplesUp consecutive samples below the threshold, then resume scanning for the next pulse
* - Alternatively, use the tstarts provided as input parameters
*   - Obtain the maximum derivative (maxDERs) of pulses whose tstarts were provided
*
*
* Parameters:
* - maxPulsesPerRecord: Expected maximum number of events per record (used to size GSL variables)
* - der: First derivative of the (low-pass filtered) record
* - adaptativethreshold: Threshold
* - nSamplesUp: Number of consecutive samples above the threshold required to detect a pulse
* - reconstruct_init: Structure that initializes the reconstruction parameters (pointer and values)
*                     This function uses 'pulse_length', 'tstartPulse1', 'tstartPulse2' and 'tstartPulse3'
* - numberPulses: Number of pulses detected
* - tstartgsl: Starting times of detected events (samples)
* - flagTruncated: Flag indicating truncated events (only initial truncated pulses are classified here)
* - maxDERgsl: Maximum of the derivative of the event
******************************************************************************/
int findTstartCAL(
	int maxPulsesPerRecord,

	gsl_vector *der,
	double adaptativethreshold,
	int nSamplesUp,

	ReconstructInitSIRENA *reconstruct_init,

	int *numberPulses,
	
	gsl_vector **tstartgsl,
	gsl_vector **flagTruncated,
	gsl_vector **maxDERgsl)
{
	string message="";
	char valERROR[256];

	// Declare variables
	int szRw = der->size;	 // Size of segment to process
	*numberPulses = 0;
	bool foundPulse = false;
	int index = 0;		// To go through the elements of a vector
	
	// Allocate GSL vectors
	// It is not necessary to check the allocation because 'maxPulsesPerRecord'='EventListSize'(input parameter) must already be > 0
	if (*tstartgsl)		{gsl_vector_free(*tstartgsl); *tstartgsl = 0;}
	*tstartgsl = gsl_vector_alloc(maxPulsesPerRecord);	
	if (*flagTruncated)	{gsl_vector_free(*flagTruncated); *flagTruncated = 0;}
	*flagTruncated = gsl_vector_alloc(maxPulsesPerRecord);
	gsl_vector_set_zero(*flagTruncated);
	if (*maxDERgsl)	{gsl_vector_free(*maxDERgsl); *maxDERgsl = 0;}
	*maxDERgsl = gsl_vector_alloc(maxPulsesPerRecord);	// Maximum of the first derivative
	gsl_vector_set_all(*maxDERgsl,-1E3);

	int cntUp = 0;
	int cntDown = 0;
	double possibleTstart = -999.0;
	double possiblemaxDER = -999.0;
        
	// To provide the tstarts (or not)
	bool findTstarts = true;
        if ((isNumber(reconstruct_init->tstartPulse1)) && (atoi(reconstruct_init->tstartPulse1) != 0)) findTstarts = false;
	
    /*cout<<"threshold (findTstartCAL): "<<adaptativethreshold<<endl;
    for (int kkk=3490;kkk<3700;kkk++)
        cout<<kkk<<" "<<gsl_vector_get(der,kkk)<<endl;*/

	if (findTstarts == true)
	{
		// It looks for a pulse
		// If a pulse is found (foundPulse==true) => It looks for another pulse
		do
		{
			foundPulse = false;
			
			// It looks for a pulse since the beginning (or the previous pulse) to the end of the record
			while (index < szRw-1)
			{
				if (foundPulse == false)
				{
					// The first condition to detect a pulse is that the adjustedDerivative was over the threshold
					if (gsl_vector_get(der,index) > adaptativethreshold)
					{
                        cntUp++;
						if (cntUp == 1)
						{
							possibleTstart = index;
							possiblemaxDER = gsl_vector_get(der,index);
						}
						else if (cntUp == nSamplesUp)
						{
							if (*numberPulses == maxPulsesPerRecord)
							{
								sprintf(valERROR,"%d",__LINE__+5);
								string str(valERROR);
								message = "Found pulses in record>'EventListSize'(input parameter) => Change EventListSize or check if the threshold is too low => Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                                str.clear();
								EP_PRINT_ERROR(message,EPFAIL);
							}
							gsl_vector_set(*maxDERgsl,*numberPulses,possiblemaxDER);
							gsl_vector_set(*tstartgsl,*numberPulses,possibleTstart);
							if (possibleTstart == 0)	gsl_vector_set(*flagTruncated,*numberPulses,1);
							*numberPulses = *numberPulses +1;
							foundPulse = true;
							cntUp = 0;
						}
						cntDown = 0;
					}
					else cntUp = 0;
				}
				else
				{
					if (gsl_vector_get(der,index) > gsl_vector_get(*maxDERgsl,*numberPulses-1))
					{
						gsl_vector_set(*maxDERgsl,*numberPulses-1,gsl_vector_get(der,index));
					}
					else if (gsl_vector_get(der,index) < adaptativethreshold)
					{
						cntUp = 0;
						cntDown++;
						if (cntDown == nSamplesUp) // nSamplesUp samples under the threshold in order to look for another pulse
						{
							foundPulse = false; 
							cntDown = 0;
						}
					}
					else if (gsl_vector_get(der,index) > adaptativethreshold)
					{
						cntDown = 0;
					}
				}
				index++;
			}
		} while (foundPulse == true);
	}
	else
	{
		gsl_vector_view temp;
		// It is not necessary to check the allocation because 'reconstruct_init->pulse_length'='PulseLength'(input parameter) has been checked previously
		gsl_vector *model = gsl_vector_alloc(reconstruct_init->pulse_length);

		gsl_vector *tstartPulsei = gsl_vector_alloc(3);
		gsl_vector_set(tstartPulsei,1,reconstruct_init->tstartPulse2);
		gsl_vector_set(tstartPulsei,2,reconstruct_init->tstartPulse3);

		if (reconstruct_init->tstartPulse2 == 0) 	*numberPulses = 1;
		else if (reconstruct_init->tstartPulse3 == 0) 	*numberPulses = 2;
		else						*numberPulses = 3;

		for (int i=0;i<*numberPulses;i++)
		{
			gsl_vector_set(*tstartgsl,i,gsl_vector_get(tstartPulsei,i));

			if (i != *numberPulses-1)	
			{
				if ((gsl_vector_get(tstartPulsei,i) < 0) || (gsl_vector_get(tstartPulsei,i) > der->size-2)
					|| (gsl_vector_get(tstartPulsei,i+1)-gsl_vector_get(tstartPulsei,i) < 1) || (gsl_vector_get(tstartPulsei,i+1)-gsl_vector_get(tstartPulsei,i) > der->size-gsl_vector_get(tstartPulsei,i)))
				{
					sprintf(valERROR,"%d",__LINE__+5);
					string str(valERROR);
					message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                    str.clear();
					EP_PRINT_ERROR(message,EPFAIL);
				}
				temp = gsl_vector_subvector(der,gsl_vector_get(tstartPulsei,i),gsl_vector_get(tstartPulsei,i+1)-gsl_vector_get(tstartPulsei,i));
			}
			else
			{
				if ((gsl_vector_get(tstartPulsei,i) < 0) || (gsl_vector_get(tstartPulsei,i) > der->size-2)
					|| (szRw-gsl_vector_get(tstartPulsei,i) < 1) || (szRw-gsl_vector_get(tstartPulsei,i) > der->size-gsl_vector_get(tstartPulsei,i)))
				{
					sprintf(valERROR,"%d",__LINE__+5);
					string str(valERROR);
					message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                    str.clear();
					EP_PRINT_ERROR(message,EPFAIL);
				}
				temp = gsl_vector_subvector(der,gsl_vector_get(tstartPulsei,i),szRw-gsl_vector_get(tstartPulsei,i));
			}
			
			gsl_vector_set(*maxDERgsl,i,gsl_vector_max(&temp.vector));
		}

		gsl_vector_free(tstartPulsei); tstartPulsei = 0;
		gsl_vector_free(model); model = 0;
	}
	
	message.clear();

	return (EPOK);
}
/*xxxx end of SECTION 12 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 13 ************************************************************
* InitialTriggering function: This function detects the first pulse in the input vector, which is the first derivative of the (low-pass filtered) record.
*
* - Declare variables
* - Determine the tstart of the first pulse by checking where derivative values exceed the threshold
* - Alternatively, use the tstart provided as an input parameter
*
* Parameters:
* - derivative: First derivative of the (low-pass filtered) record
* - nSgms: Number of sigmas used to establish the threshold
* - scalefactor: Scale factor used to calculate the LPF box-car length
* - samplingRate: Sampling rate
* - stopCriteriamkc: Parameter used in medianKappaClipping (%)
* - kappamkc: Parameter used in medianKappaClipping
* - triggerCondition: Output flag; true if the first event is found, false otherwise
* - tstart: Start time of the first event (samples)
* - flagTruncated: Output flag indicating if the first event is truncated (only the initial truncated events are classified inside this function)
* - threshold: Threshold value
****************************************/
int InitialTriggering(
	gsl_vector *derivative,

	double nSgms,
	double scalefactor,
	double samplingRate,
	double stopcriteriamkc,
	double kappamkc,

	bool *triggerCondition,
	int *tstart,
	int *flagTruncated,

	double threshold)
{
	string message = "";

	// Declare variables
	int sizeRecord = derivative->size;	// Size of segment to process
	int i = 0;

	*triggerCondition = false;

	//*threshold = 30; // samprate = 156.250 kHz
	//*threshold = 55; // samprate/2 = 78.125 kHz
	
	while (i < sizeRecord-1)
        {
            if (gsl_vector_get(derivative,i) > threshold)
            {
                *triggerCondition = true;
                *tstart = i;
                if (i == 0)	*flagTruncated = 1;
                else		*flagTruncated = 0;
                
                break;
            }
            
            i++;
        }
        
    message.clear();

	return(EPOK);
}
/*xxxx end of SECTION 13 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 14 ************************************************************
 * FindSecondaries function: This function runs after 'InitialTriggering' to find all events (except the first one) in the first derivative
 *                           of the (low-pass filtered) record using the Adjusted Derivative detection method.
*
* - Declare variables
* - Establish the slope criteria of the derivative depending on the sampling rate
* - Search for events in the record:
*   If a pulse is found ('foundPulse' == true), continue searching for additional events
*   Event search is performed from the beginning (or the previous event) to the end of the record
*    - First condition to detect an event: 'adjustedDerivative' exceeds the threshold
*       - Select the model of the detected pulse from the library using the first sample of the derivative ('samp1DER')
*       - Compute dot product between the detected pulse and the pulse template over 3 different lags
*           - If the maximum of the dot product is found: stop calculating more lags
*           - If the maximum is not found: calculate additional lags (limited to 5)
*       - If the maximum dot product is not found:
*           - Set 'tstart' as the first sample crossing above the threshold (without jitter)
*           - Average the first 4 samples of the derivative
*           - Select model for subtraction (by using 'find_model_samp1DERsNoReSCLD')
*       - If the maximum dot product is found:
*           - Parabola analytically defined => Locate its maximum => Update 'tstart' (with jitter)
*           - Iterative template extraction from the library:
*               - samp1DER correction
*               - Find model from the library by using corrected samp1DER
*               - Dot product over 3 lags
*               - Parabola (locate maximum of the parabola)
*               - samp1DER correction
*               - Find model to subtract
*               - Template correction
*               - Average first 4 samples of the derivative
*    - Second condition to detect an event: slope of the derivative meets the criteria
*       - Subtract the model from the adjusted derivative
* - Free allocated GSL vectors
*
* Parameters:
*  - maxPulsesPerRecord: Expected maximum number of events per record (used to size GSL variables)('EventListSize')
*  - adjustedDerivative: First derivative of the (low-pass filtered) record
*  - adaptativethreshold: Threshold
*  - samprate: Sampling rate
*  - reconstruct_init: Structure that initializes the reconstruction parameters (pointer and values)
*        This function uses 'pulse_length', 'tstartPulsex', 'EnergyMethod', and the templates
*  - tstartFirstEvent: Starting time of the first event in the record (samples) (found by 'InitialTriggering')
*  - numberPulses: Number of detected events
*  - tstartgsl: Starting times of detected events (samples)
*  - flagTruncated: Flag indicating truncated events (only initial truncated pulses are classified here)
*  - maxDERgsl: Maximum of the derivative of the event
*        Used by 'find_matchfilter', 'find_matchfilterDAB', 'find_optimalfilter',
*        'find_optimalfilterDAB', and 'find_Esboundary'
*  - samp1DERgsl: Average of the first 4 samples of the derivative of the event
*  - lagsgsl: Number of lags used to establish tstart (currently limited to 5)
****************************************/
int FindSecondaries(
	int maxPulsesPerRecord,

	gsl_vector *adjustedDerivative,
	double adaptativethreshold,
    double samprate,

	ReconstructInitSIRENA *reconstruct_init,

	int tstartFirstEvent,

	int *numberPulses,
	gsl_vector **tstartgsl,
	gsl_vector **flagTruncated,
	gsl_vector **maxDERgsl,
	gsl_vector **samp1DERgsl,
    gsl_vector **lagsgsl)
{
	string message = "";
	char valERROR[256];

	// Declare variables
	bool foundPulse = false;
	int sizeRecord = adjustedDerivative->size;		// Size of segment to process
	*numberPulses = 0;
	gsl_vector_set_all(*maxDERgsl,-1E3);
	gsl_vector_set_all(*tstartgsl,-1E3);
    gsl_vector_set_all(*lagsgsl,-1E3);
	int i = tstartFirstEvent;
	// It is not necessary to check the allocation because 'reconstruct_init->pulse_length'='PulseLength'(input parameter) has been checked previously
    int pulse_length_ToConvolve = 25; // Instead of using pulse_length
    int pulse_length_ToSubtract = 100; // Instead of using pulse_length, because the results are equal
    gsl_vector *modelToConvolve = gsl_vector_alloc(pulse_length_ToConvolve);
    gsl_vector *modelToSubtract = gsl_vector_alloc(pulse_length_ToSubtract);
    double tstartJITTER;
    int indexMinNew,indexMaxNew;
    gsl_vector *indexMin;
    gsl_vector *indexMax;
    indexMin = gsl_vector_alloc(10);
    indexMax = gsl_vector_alloc(10);
    gsl_vector_set_all(indexMin,9999);
    gsl_vector_set_all(indexMax,9999);
    int i_indexMin, i_indexMax;
    int indexM = 0;
    double samp1DER_Aux;
    double m;
    double prev_samp1DER_Aux, next_samp1DER_Aux;
	
	// It is not necessary to check the allocation because 'maxPulsesPerRecord'='EventListSize'(input parameter) must already be > 0
	gsl_vector *index_maxDERgsl = gsl_vector_alloc(maxPulsesPerRecord);	// Index where the maximum of the first derivative of the (low-pass filtered) event is
    int ider;
	
	int numlags;	// Or 1 if NO lags 
	gsl_vector *lags_vector;
	gsl_vector *convolutionLags;
	int indexmax;
	
	double a,b,c;
	double xmax;
    bool exitLags = false;
    int newLag;
    double newconvolutionLags;
    int indexLags;
    gsl_vector *sublags_vector = gsl_vector_alloc(3);
    gsl_vector *subconvolutionLags_vector = gsl_vector_alloc(3);
        
    gsl_vector *ThreePoints_x = gsl_vector_alloc(3);
    gsl_vector_set(ThreePoints_x,0,1);
    gsl_vector_set(ThreePoints_x,1,2);
    gsl_vector_set(ThreePoints_x,2,3);
    gsl_vector *ThreePoints_y = gsl_vector_alloc(3);
    double a3Points,b3Points;
    double angleStart1 = -999.0;
        
    // Establishing the criteria of the slope of the derivative depending on the sampling rate
    double criteriaDER_value;
    if (samprate == 156250)
        //criteriaDER_value = 86.7; // In degrees,  samprate = 156250 Hz
        criteriaDER_value = 88.3; // In degrees,  samprate = 156250 Hz
    else if (samprate == 156250/2)
        //criteriaDER_value = 87.5; // In degrees, samprate/2 = 78125 Hz
        criteriaDER_value = 89; // In degrees, samprate/2 = 78125 Hz
    else criteriaDER_value = 90; //!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!We don't know the criteria to be used
        
    double sum_samp1DER;
    int limitMin, limitMax;
        
    numlags = 3;
    lags_vector = gsl_vector_alloc(numlags);
    convolutionLags = gsl_vector_alloc(numlags);
        
    int tstartWITHOUTLags = -999;
        
    // It looks for a pulse
    // If a pulse is found (foundPulse==true) => It looks for another pulse
    do
    {
        foundPulse = false;

        // It looks for a pulse since the beginning (or the previous pulse) to the end of the record
        while (i < sizeRecord-1)
        {
            if (foundPulse == false)
            {
                // The first condition to detect a pulse is that the adjustedDerivative was over the threshold
                if (gsl_vector_get(adjustedDerivative,i) > adaptativethreshold)
                {
                    if (*numberPulses == (int)((*maxDERgsl)->size))
                    {
                        sprintf(valERROR,"%d",__LINE__+5);
                        string str(valERROR);
                        message = "Found pulses in record>'EventListSize'(input parameter) => Change EventListSize or check if the threshold is too low => Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                        str.clear();
                        EP_PRINT_ERROR(message,EPFAIL);
                    }
                    gsl_vector_set(*maxDERgsl,*numberPulses,gsl_vector_get(adjustedDerivative,i));
                    gsl_vector_set(index_maxDERgsl,*numberPulses,i);
                    gsl_vector_set(*samp1DERgsl,*numberPulses,gsl_vector_get(adjustedDerivative,i));
                    gsl_vector_set(*tstartgsl,*numberPulses,i);
                    tstartWITHOUTLags = i;
                    if (i == 0)	gsl_vector_set(*flagTruncated,*numberPulses,1);
                    *numberPulses = *numberPulses +1;
                    foundPulse = true;
                    if (i == 0)
                        EP_PRINT_ERROR("FIRST sample is being above the threshold",-999);

                    indexM = 0;
                }
                i++;
            }
            else
            {
                gsl_vector_set_zero(convolutionLags);
                exitLags = false;
                if ((((strcmp(reconstruct_init->EnergyMethod,"I2RALL") == 0) && (gsl_vector_get(index_maxDERgsl,*numberPulses-1)-gsl_vector_get(*tstartgsl,*numberPulses-1) >= 0)) ||((strcmp(reconstruct_init->EnergyMethod,"I2RALL") != 0) && (gsl_vector_get(index_maxDERgsl,*numberPulses-1)-gsl_vector_get(*tstartgsl,*numberPulses-1) >= 0))) && (i < sizeRecord-1))
                {
                    ider = gsl_vector_get(index_maxDERgsl,*numberPulses-1)+1;
                    while (gsl_vector_get(adjustedDerivative,ider) > gsl_vector_get(*maxDERgsl,*numberPulses-1))
                    {
                        gsl_vector_set(*maxDERgsl,*numberPulses-1,gsl_vector_get(adjustedDerivative,ider));
                        ider++;
                        if (ider == (int)(adjustedDerivative->size))       break;

                    }
                        
                    // Select the model of the found pulse from the library by using the 1st sample of the derivative (samp1DER)
                    if (find_model_samp1DERsNoReSCLD(gsl_vector_get(*samp1DERgsl,*numberPulses-1), reconstruct_init, &modelToConvolve, &indexMinNew, &indexMaxNew))
                    {
                        message = "Cannot run find_model_samp1DERs routine";
                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                    }
                        
                    if (numlags != 1)
                    {
                        for (int j=0;j<numlags;j++)	gsl_vector_set(lags_vector,j,-numlags/2+j);

                        indexLags = 0;
                            
                        // Dot product between the detected pulse and the pulse template in 3 different lags
                        for (int j=0;j<numlags;j++)
                        {
                            for (int k=0;k<pulse_length_ToConvolve;k++)
                            {
                                if (gsl_vector_get(*tstartgsl,*numberPulses-1)+gsl_vector_get(lags_vector,j) < 0)
                                    gsl_vector_set(convolutionLags,j,-999.0);
                                else if (gsl_vector_get(*tstartgsl,*numberPulses-1)+gsl_vector_get(lags_vector,j) > sizeRecord)
                                    gsl_vector_set(convolutionLags,j,-999.0);
                                else
                                {
                                    if (gsl_vector_get(*tstartgsl,*numberPulses-1)+gsl_vector_get(lags_vector,j)+k < sizeRecord)
                                    {
                                        gsl_vector_set(convolutionLags,j,gsl_vector_get(convolutionLags,j)+gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+gsl_vector_get(lags_vector,j)+k)*gsl_vector_get(modelToConvolve,k));
                                    }
                                    else
                                        break;
                                }
                            }
                        }
                            
                        indexmax = gsl_vector_max_index(convolutionLags);
                            
                        if (indexmax == 1)
                        // If maximum of the dot product found => Stop calculating dot products in more lags
                        {
                            gsl_vector_set(*lagsgsl,*numberPulses-1,numlags);
                            exitLags = true;
                        }
                        else
                            // If maximum of the dot product not found => Calculate dot products in more lags (number of lags is limited to 5)
                        {
                            do
                            {
                                indexLags = indexLags + 1;
                                if (indexmax == 0)
                                {
                                    newLag = gsl_vector_get(lags_vector,0)-indexLags;
                                    gsl_vector_set(convolutionLags,2,gsl_vector_get(convolutionLags,1));
                                    gsl_vector_set(convolutionLags,1,gsl_vector_get(convolutionLags,0));
                                }
                                else
                                {
                                    newLag = gsl_vector_get(lags_vector,2)+indexLags;
                                    gsl_vector_set(convolutionLags,0,gsl_vector_get(convolutionLags,1));
                                    gsl_vector_set(convolutionLags,1,gsl_vector_get(convolutionLags,2));
                                }

                                if (gsl_vector_get(*tstartgsl,*numberPulses-1)+newLag < 0)  break;

                                newconvolutionLags = 0.0;
                                for (int k=0;k<pulse_length_ToConvolve;k++)
                                {
                                    if (gsl_vector_get(*tstartgsl,*numberPulses-1)+newLag < 0)
                                        newconvolutionLags = -999.0;
                                    else if (gsl_vector_get(*tstartgsl,*numberPulses-1)+newLag > sizeRecord)
                                        newconvolutionLags = -999.0;
                                    else
                                    {
                                        if (gsl_vector_get(*tstartgsl,*numberPulses-1)+newLag+k < sizeRecord)
                                        {
                                            newconvolutionLags = newconvolutionLags +                                                                                       +gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+newLag+k)*gsl_vector_get(modelToConvolve,k);
                                        }
                                        else
                                            break;
                                    }
                                }

                                if (indexmax == 0)
                                {
                                    if (newconvolutionLags < gsl_vector_get(convolutionLags,1))
                                    {
                                        exitLags = true;
                                        gsl_vector_set(lags_vector,0,newLag);
                                        gsl_vector_set(lags_vector,1,newLag+1);
                                        gsl_vector_set(lags_vector,2,newLag+2);
                                    }
                                    gsl_vector_set(convolutionLags,0,newconvolutionLags);
                                    gsl_vector_set(*lagsgsl,*numberPulses-1,fabs(newLag)+2);
                                }
                                else
                                {
                                    if (newconvolutionLags < gsl_vector_get(convolutionLags,1))
                                    {
                                        exitLags = true;
                                        gsl_vector_set(lags_vector,2,newLag);
                                        gsl_vector_set(lags_vector,1,newLag-1);
                                        gsl_vector_set(lags_vector,0,newLag-2);
                                    }
                                    gsl_vector_set(convolutionLags,2,newconvolutionLags);
                                    gsl_vector_set(*lagsgsl,*numberPulses-1,fabs(newLag)+2);
                                }
                            } while ((exitLags == false) && (gsl_vector_get(*lagsgsl,*numberPulses-1) < 5));
                        }
                            
                        if (exitLags == false)
                        // If maximum of the dot product not found
                        {
                            // tstart is the first sample crossing above the threshold (without jitter)
                            tstartJITTER = gsl_vector_get(*tstartgsl,*numberPulses-1);

                            // Average of the first 4 samples of the derivative
                            sum_samp1DER = 0.0;
                            limitMin = 0;
                            limitMax = 3;
                            for (int index_samp1DER=limitMin;index_samp1DER<=limitMax;index_samp1DER++)
                            {
                                if (gsl_vector_get(*tstartgsl,*numberPulses-1)+index_samp1DER > sizeRecord-1)
                                {
                                    limitMax = index_samp1DER-1;
                                    limitMin = limitMax-3;
                                }
                            }

                            for (int index_samp1DER=limitMin;index_samp1DER<=limitMax;index_samp1DER++)
                            {
                                sum_samp1DER = sum_samp1DER + gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+index_samp1DER);
                            }
                            gsl_vector_set(*samp1DERgsl,*numberPulses-1,sum_samp1DER/4.0);

                            // Find model in order to subtract
                            if (find_model_samp1DERsNoReSCLD(gsl_vector_get(*samp1DERgsl,*numberPulses-1), reconstruct_init, &modelToSubtract,&indexMinNew,&indexMaxNew))
                            {
                                message = "Cannot run find_model_samp1DERs routine";
                                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                            }
                        }
                        else
                        // If maximum of the dot product found
                        {
                            // Parabola analytically defined
                            if (parabola3Pts (lags_vector, convolutionLags, &a, &b, &c))
                            {
                                message = "Cannot run routine parabola3Pts";
                                EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                            }

                            // Maximum of the parabola
                            xmax = -b/(2*a);

                            // New tstart (with jitter)
                            tstartJITTER = gsl_vector_get(*tstartgsl,*numberPulses-1)+xmax;
                            if (xmax >= 0)
                            {
                                gsl_vector_set(*tstartgsl,*numberPulses-1,gsl_vector_get(*tstartgsl,*numberPulses-1)+floor(xmax));
                                xmax = xmax - floor(xmax);
                            }
                            else
                            {
                                gsl_vector_set(*tstartgsl,*numberPulses-1,gsl_vector_get(*tstartgsl,*numberPulses-1)+ceil(xmax));
                                xmax = xmax - ceil(xmax);
                            }
                                
                            // Iterative process in order to extract the best template from the library
                            do
                            {
                                // samp1DER correction
                                samp1DER_Aux = gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1));
                                if (xmax < 0)
                                {
                                    prev_samp1DER_Aux = gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)-1);
                                    m = (samp1DER_Aux-prev_samp1DER_Aux);   // m=(y1-y0)/(x1-x0)    x1-x0=1
                                    gsl_vector_set(*samp1DERgsl,*numberPulses-1,m*(1+xmax)+prev_samp1DER_Aux);
                                }
                                else if (xmax > 0)
                                {
                                    next_samp1DER_Aux = gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+1);
                                    m = (next_samp1DER_Aux-samp1DER_Aux);   // m=(y1-y0)/(x1-x0)    x1-x0=1
                                    gsl_vector_set(*samp1DERgsl,*numberPulses-1,m*xmax+samp1DER_Aux);
                                }
                                else
                                {
                                    gsl_vector_set(*samp1DERgsl,*numberPulses-1,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-
                                    1)));
                                }

                                gsl_vector_set(indexMin,indexM,indexMinNew);
                                gsl_vector_set(indexMax,indexM,indexMaxNew);
                                    
                                // Find the model from the library by using the corrected samp1DER
                                if (find_model_samp1DERsNoReSCLD(gsl_vector_get(*samp1DERgsl,*numberPulses-1), reconstruct_init, &modelToConvolve,&indexMinNew,&indexMaxNew))
                                {
                                    message = "Cannot run find_model_samp1DERs routine";
                                    EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                }

                                // Dot product in 3 lags
                                for (int j=0;j<numlags;j++)	gsl_vector_set(lags_vector,j,-numlags/2+j);
                                gsl_vector_set_zero(convolutionLags);
                                for (int j=0;j<numlags;j++)
                                {
                                    for (int k=0;k<pulse_length_ToConvolve;k++)
                                    {
                                        if (gsl_vector_get(*tstartgsl,*numberPulses-1)+gsl_vector_get(lags_vector,j) < 0)
                                            gsl_vector_set(convolutionLags,j,-999.0);
                                        else if (gsl_vector_get(*tstartgsl,*numberPulses-1)+gsl_vector_get(lags_vector,j) > sizeRecord)
                                            gsl_vector_set(convolutionLags,j,-999.0);
                                        else
                                        {
                                            if (gsl_vector_get(*tstartgsl,*numberPulses-1)+gsl_vector_get(lags_vector,j)+k < sizeRecord)
                                            {
                                                gsl_vector_set(convolutionLags,j,gsl_vector_get(convolutionLags,j)+gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+gsl_vector_get(lags_vector,j)+k)*gsl_vector_get(modelToConvolve,k));
                                            }
                                            else
                                                break;
                                        }
                                    }
                                }

                                // Locate the maximum of the parabola
                                if (parabola3Pts (lags_vector, convolutionLags, &a, &b, &c))
                                {
                                    message = "Cannot run routine parabola3Pts";
                                    EP_PRINT_ERROR(message,EPFAIL); return(EPFAIL);
                                }

                                xmax = -b/(2*a);
                                if (xmax >= 0)
                                {
                                    gsl_vector_set(*tstartgsl,*numberPulses-1,gsl_vector_get(*tstartgsl,*numberPulses-1)+floor(xmax));
                                    xmax = xmax - floor(xmax);
                                }
                                else
                                {
                                    gsl_vector_set(*tstartgsl,*numberPulses-1,gsl_vector_get(*tstartgsl,*numberPulses-1)+ceil(xmax));
                                    xmax = xmax - ceil(xmax);
                                }
                                tstartJITTER = gsl_vector_get(*tstartgsl,*numberPulses-1)+xmax;
                                if ((tstartJITTER < 0) || (tstartJITTER >= sizeRecord))   break;
                                samp1DER_Aux = gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1));
                                    
                                i_indexMin = 999;
                                for (int k=0;k<=indexM;k++)
                                {
                                    if (gsl_vector_get(indexMin,k) == indexMinNew)
                                    {
                                        i_indexMin = k;
                                        break;
                                    }
                                }
                                i_indexMax = -999;
                                for (int k=0;k<=indexM;k++)
                                {
                                    if (gsl_vector_get(indexMax,k) == indexMaxNew)
                                    {
                                        i_indexMax = k;
                                        break;
                                    }
                                }

                                indexM = indexM + 1;
                            } while ((i_indexMin != i_indexMax) && (gsl_vector_get(*tstartgsl,*numberPulses-1)+1 < sizeRecord));

                            if ((tstartJITTER >= 0) && (tstartJITTER+1 < sizeRecord))
                            {
                                // samp1der correction
                                samp1DER_Aux = gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1));
                                if (xmax < 0)
                                {
                                    prev_samp1DER_Aux = gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)-1);
                                    m = (samp1DER_Aux-prev_samp1DER_Aux);   // m=(y1-y0)/(x1-x0)    x1-x0=1
                                    gsl_vector_set(*samp1DERgsl,*numberPulses-1,m*(1+xmax)+prev_samp1DER_Aux);
                                }
                                else if (xmax > 0)
                                {
                                    next_samp1DER_Aux = gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+1);
                                    m = (next_samp1DER_Aux-samp1DER_Aux);   // m=(y1-y0)/(x1-x0)    x1-x0=1
                                    gsl_vector_set(*samp1DERgsl,*numberPulses-1,m*xmax+samp1DER_Aux);
                                }
                                else
                                {
                                    gsl_vector_set(*samp1DERgsl,*numberPulses-1,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)));
                                }

                                if (reconstruct_init->detectSP == 1)
                                {
                                    // Find model in order to subtract
                                    gsl_vector *modelToSubtract_Aux = gsl_vector_alloc(pulse_length_ToSubtract);
                                    if (find_model_samp1DERs(gsl_vector_get(*samp1DERgsl,*numberPulses-1), reconstruct_init, &modelToSubtract_Aux))
                                    {
                                        message = "Cannot run find_model_samp1DERs routine";
                                        EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                                    }
                                        
                                    // Template correction
                                    for (int j=0;j<pulse_length_ToSubtract;j++)
                                    {
                                        if (xmax < 0)
                                        {
                                            if (j != pulse_length_ToSubtract-1)
                                                gsl_vector_set(modelToSubtract,j,(gsl_vector_get(modelToSubtract_Aux,j+1)-      gsl_vector_get(modelToSubtract_Aux,j))*(-xmax)+gsl_vector_get(modelToSubtract_Aux,j));

                                            else
                                                gsl_vector_set(modelToSubtract,j,gsl_vector_get(modelToSubtract_Aux,j)); //?????????????????????
                                        }
                                        else if (xmax > 0)
                                        {
                                            if (j == 0)
                                            {
                                                gsl_vector_set(modelToSubtract,j,(gsl_vector_get(modelToSubtract_Aux,j)-0)*(1-xmax)+0);
                                            }
                                            else
                                            {
                                                gsl_vector_set(modelToSubtract,j,(gsl_vector_get(modelToSubtract_Aux,j)-gsl_vector_get(modelToSubtract_Aux,j-1))*(1-xmax)+gsl_vector_get(modelToSubtract_Aux,j-1));
                                            }
                                        }
                                        else
                                        {
                                            gsl_vector_memcpy(modelToSubtract,modelToSubtract_Aux);
                                        }
                                    }
                                        
                                    gsl_vector_free(modelToSubtract_Aux); modelToSubtract_Aux = 0;
                                }
                                else
                                    gsl_vector_set_all(modelToSubtract,1e6);
                                    
                                // Average of the first 4 samples of the derivative
                                sum_samp1DER = 0.0;
                                limitMin = 0;
                                limitMax = 3;
                                for (int index_samp1DER=limitMin;index_samp1DER<=limitMax;index_samp1DER++)
                                {
                                    if (gsl_vector_get(*tstartgsl,*numberPulses-1)+index_samp1DER > sizeRecord-1)
                                    {
                                        limitMax = index_samp1DER-1;
                                        limitMin = limitMax-3;
                                    }
                                }

                                for (int index_samp1DER=limitMin;index_samp1DER<=limitMax;index_samp1DER++)
                                {
                                    sum_samp1DER = sum_samp1DER + gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+index_samp1DER);
                                }
                                gsl_vector_set(*samp1DERgsl,*numberPulses-1,sum_samp1DER/4.0);
                            }
                        }
                    }
                        
                    // Slope of the straight line define by the tstart (digitized sample), and the preceding sample and the following one
                    if ((tstartJITTER >= 0) && (tstartJITTER+2 < sizeRecord))
                    {
                            
                        if (gsl_vector_get(*tstartgsl,*numberPulses-1) == 0)
                        {
                            gsl_vector_set(ThreePoints_y,0,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)));
                            gsl_vector_set(ThreePoints_y,1,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+1));
                            gsl_vector_set(ThreePoints_y,2,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+2));
                        }
                        else if (gsl_vector_get(*tstartgsl,*numberPulses-1) == sizeRecord-1)
                        {
                            gsl_vector_set(ThreePoints_y,0,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)-2));
                            gsl_vector_set(ThreePoints_y,1,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)-1));
                            gsl_vector_set(ThreePoints_y,2,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)));
                        }
                        else
                        {
                            gsl_vector_set(ThreePoints_y,0,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)-1));
                            gsl_vector_set(ThreePoints_y,1,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)));
                            gsl_vector_set(ThreePoints_y,2,gsl_vector_get(adjustedDerivative,gsl_vector_get(*tstartgsl,*numberPulses-1)+1));
                        }

                        //ax+b
                        if (polyFitLinear(ThreePoints_x,ThreePoints_y,&a3Points,&b3Points))
                        {
                            message = "Cannot run polyFitLinear routine";
                            EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
                        }
                        angleStart1 = atan(a3Points)*180/pi; // In degrees
                    }
                    else
                        angleStart1 = -999;
                        
                    if (((*numberPulses > 1) && ((tstartJITTER<= gsl_vector_get(*tstartgsl,*numberPulses-2)) || (fabs(tstartJITTER*(1/samprate)-gsl_vector_get(*tstartgsl,*numberPulses-2)*(1/samprate)) < 10e-6))) || (tstartJITTER < 0) || (tstartJITTER >= sizeRecord) || (angleStart1<criteriaDER_value))
                        //(angleStart1<criteriaDER_value) || (gsl_vector_get(convolutionLags,1) < 0))
                    {
                        *numberPulses = *numberPulses-1;
                        gsl_vector_set(*flagTruncated,*numberPulses,0);
                        foundPulse = false;
                    }
                    else
                    {
                        if ((*numberPulses == 1) || ((*numberPulses > 1 ) && (tstartJITTER > gsl_vector_get(*tstartgsl,*numberPulses-2))))
                        {
                            // Subtract the pulse template
                            if ((gsl_vector_get(*tstartgsl,*numberPulses-1) < 0) || (min(gsl_vector_get(*tstartgsl,*numberPulses-1)+pulse_length_ToSubtract,(double) sizeRecord)-1 > adjustedDerivative->size-1))
                            {
                                sprintf(valERROR,"%d",__LINE__+9);
                                string str(valERROR);
                                message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                                str.clear();
                                EP_PRINT_ERROR(message,EPFAIL);
                            }
                                
                            for (int j=gsl_vector_get(*tstartgsl,*numberPulses-1);j<min(gsl_vector_get(*tstartgsl,*numberPulses-1)+pulse_length_ToSubtract,(double) sizeRecord);j++)
                            {
                                gsl_vector_set(adjustedDerivative,j,gsl_vector_get(adjustedDerivative,j)-gsl_vector_get(modelToSubtract,j-gsl_vector_get(*tstartgsl,*numberPulses-1)));
                            }
                            gsl_vector_set(*tstartgsl,*numberPulses-1,tstartJITTER);  // This should be the new tstart
                                
                            if (gsl_vector_get(*flagTruncated,*numberPulses-1) == 1)	i = 0;
                            else
                            {
                                if (tstartWITHOUTLags >= floor(gsl_vector_get(*tstartgsl,*numberPulses-1)))
                                    i = tstartWITHOUTLags + 1;
                                else
                                    i = floor(gsl_vector_get(*tstartgsl,*numberPulses-1))+1;
                            }
                            foundPulse = false;
                        }
                    }
                }
                else
                {
                    if (strcmp(reconstruct_init->EnergyMethod,"I2RALL") != 0)
                    {
                        *numberPulses = *numberPulses-1;
                        gsl_vector_set(*flagTruncated,*numberPulses,0);
                        foundPulse = false;
                    }
                }
            }
        }
    } while (foundPulse == true);
        
    gsl_vector_free(lags_vector); lags_vector = 0;
    gsl_vector_free(convolutionLags); convolutionLags = 0;

	// Free allocated GSL vectors
	gsl_vector_free(index_maxDERgsl); index_maxDERgsl = 0;
	
	gsl_vector_free(modelToSubtract);modelToSubtract = 0;
    gsl_vector_free(modelToConvolve);modelToConvolve = 0;
        	
    gsl_vector_free(sublags_vector); sublags_vector = 0;
    gsl_vector_free(subconvolutionLags_vector); subconvolutionLags_vector = 0;
    gsl_vector_free(sublags_vector); sublags_vector = 0;
    gsl_vector_free(subconvolutionLags_vector); subconvolutionLags_vector = 0;
        
    gsl_vector_free(ThreePoints_x); ThreePoints_x = 0;
    gsl_vector_free(ThreePoints_y); ThreePoints_y = 0;

    if (indexMin != NULL) {gsl_vector_free(indexMin); indexMin = 0;}
    if (indexMax != NULL) {gsl_vector_free(indexMax); indexMax = 0;}
        
    message.clear();

	return(EPOK);
}
/*xxxx end of SECTION 14 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 15 ************************************************************
* find_model_samp1DERsNoReSCLD function: This function 
* 
******************************************************************************/
int find_model_samp1DERsNoReSCLD(double samp1DER, ReconstructInitSIRENA *reconstruct_init, gsl_vector **modelFound, int *indexMin, int *indexMax)
{
	string message = "";

	long nummodels = reconstruct_init->library_collection->ntemplates;
        
    gsl_vector_view temp;

	if (samp1DER < gsl_vector_get(reconstruct_init->library_collection->samp1DERs,0))
	{
        temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[0].ptemplate,0,(*modelFound)->size);
        gsl_vector_memcpy(*modelFound,&temp.vector);

        *indexMin = -999;
        *indexMax = 0;
	}
	else if (samp1DER > gsl_vector_get(reconstruct_init->library_collection->samp1DERs,nummodels-1))
	{
        temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[nummodels-1].ptemplate,0,(*modelFound)->size);
        gsl_vector_memcpy(*modelFound,&temp.vector);
                
        *indexMin = nummodels-1;
        *indexMax = -999;
	}
	else
	{
		for (int i=0;i<nummodels-1;i++)
		{
			if ((samp1DER >= gsl_vector_get(reconstruct_init->library_collection->samp1DERs,i)) && (samp1DER < gsl_vector_get(reconstruct_init->library_collection->samp1DERs,i+1)))
			{
				// Interpolate between the two corresponding rows in "models"
                *indexMin = i;
                *indexMax = i+1;
                                
                gsl_vector *modelA = gsl_vector_alloc((*modelFound)->size);
                gsl_vector *modelB = gsl_vector_alloc((*modelFound)->size);
                gsl_vector_set_zero(*modelFound);
                temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[i].ptemplate,0,(*modelFound)->size);
                gsl_vector_memcpy(modelA,&temp.vector);
                temp = gsl_vector_subvector(reconstruct_init->library_collection->pulse_templates_filder[i+1].ptemplate,0,(*modelFound)->size);
                gsl_vector_memcpy(modelB,&temp.vector);

                if (interpolate_model(modelFound,samp1DER,modelA,gsl_vector_get(reconstruct_init->library_collection->samp1DERs,i),modelB,gsl_vector_get(reconstruct_init->library_collection->samp1DERs,i+1)))
				{
					message = "Cannot run interpolate_model with two rows in models";
					EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
				}
				
				gsl_vector_free(modelA); modelA = 0;
                gsl_vector_free(modelB); modelB = 0;

				break;
			}
		}
	}
	
	message.clear();

    return(EPOK);
}
/*xxxx end of SECTION 15 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 16 ************************************************************
* smoothDerivative function: This function applies the smooth derivative to the input vector
*
* Parameters:
* - invector: Input/Ouput GSL vector (input vector/smooth differentiated input vector)
* - N: box-car length (it must be an even number)
******************************************************************************/
int smoothDerivative (gsl_vector **invector, int N)
{
    if (N % 2 != 0)   // Odd number
    {
        string message = "In the smoothDerivative function, N must be an even number";
        EP_PRINT_ERROR(message, EPFAIL);
        return EPFAIL;
    }
    else    // Even number
    {
        size_t n = (*invector)->size;
        int half = N / 2;

        // Create filter: [-1, ..., -1, 1, ..., 1]
        std::vector<double> filter(N, 0.0);
        for (int i = 0; i < half; ++i) filter[i] = -1.0;
        for (int i = half; i < N; ++i) filter[i] = 1.0;

        gsl_vector *newvec = gsl_vector_alloc(n);

        // Calculate derivative from index half to (n - N + half)
        size_t last_valid_index = n - N + half;
        for (size_t i = half; i <= last_valid_index; ++i) {
            double sum = 0.0;
            for (int j = 0; j < N; ++j) {
                sum += filter[j] * gsl_vector_get(*invector, i - half + j);
            }
            gsl_vector_set(newvec, i, sum);
        }

        // Set 0s at the beginning
        for (int i = 0; i < half; ++i) {
            gsl_vector_set(newvec, i, 0.0);
        }

        // Repeat the last valid derivative value for the remaining indices
        double last_value = gsl_vector_get(newvec, last_valid_index);
        for (size_t i = last_valid_index + 1; i < n; ++i) {
            gsl_vector_set(newvec, i, last_value);
        }

        gsl_vector_memcpy(*invector,newvec);
        gsl_vector_free(newvec);
    }

    return EPOK;
}
/*xxxx end of SECTION 16 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 17 ************************************************************
 * FindSecondariesSTC function: This function runs after 'InitialTriggering' to find all events (except the first one) in the first derivative
 *                           of the (low-pass filtered) record using the Single Threshold Crossing detection method.
*
* This function scans all values of the derivative (after low-pass filtering the record)
* until it finds nSamplesUp consecutive values (more than one sample is required due to
* noise) above the threshold.
* To search for additional pulses, it then looks for nSamplesDown consecutive values
* (also due to noise) below the threshold, and afterwards it starts scanning again.
*
* Parameters:
* - maxPulsesPerRecord: Expected maximum number of events per record (used to size GSL variables)('EventListSize')
* - der: First derivative of the (low-pass filtered) record
* - adaptativethreshold: Threshold
* - reconstruct_init: Structure that initializes the reconstruction parameters (pointer and values)
*                     This function uses 'pulse_length', 'tstartPulse1', 'tstartPulse2', 'samplesUp', 'samplesDown'
* - tstartFirstEvent: Staring time of the first event of the record (samples) (found by 'InitialTriggering')
* - numberPulses: Number of detected pulses
* - tstartgsl: Starting times of detected events (samples)
* - flagTruncated: Flag indicating truncated events (only initial truncated pulses are classified here)
* - maxDERgsl: Maximum of the derivative of the event
* - samp1DERgsl: Average of the first 4 samples of the derivative of the event
******************************************************************************/
int FindSecondariesSTC(
	int maxPulsesPerRecord,

	gsl_vector *der,
	double adaptativethreshold,

	ReconstructInitSIRENA *reconstruct_init,
 
        int tstartFirstEvent,

	int *numberPulses,
	
	gsl_vector **tstartgsl,
	gsl_vector **flagTruncated,
	gsl_vector **maxDERgsl,
    gsl_vector **samp1DERgsl
)
{
	string message="";
	char valERROR[256];

	// Declare variables
	int szRw = der->size;	 // Size of segment to process
	*numberPulses = 0;
	bool foundPulse = false;
    int i = tstartFirstEvent;
	
	int nSamplesUp = reconstruct_init->samplesUp;
	int nSamplesDown = reconstruct_init->samplesDown;
	
	// Allocate GSL vectors
	// It is not necessary to check the allocation because 'maxPulsesPerRecord'='EventListSize'(input parameter) must already be > 0
	if (*tstartgsl)		{gsl_vector_free(*tstartgsl);	*tstartgsl = 0;}
	*tstartgsl = gsl_vector_alloc(maxPulsesPerRecord);	
	if (*flagTruncated)	{gsl_vector_free(*flagTruncated); *flagTruncated = 0;}
	*flagTruncated = gsl_vector_alloc(maxPulsesPerRecord);
	gsl_vector_set_zero(*flagTruncated);
	if (*maxDERgsl)	{gsl_vector_free(*maxDERgsl); *maxDERgsl = 0;}
	*maxDERgsl = gsl_vector_alloc(maxPulsesPerRecord);	// Maximum of the first derivative
	gsl_vector_set_all(*maxDERgsl,-1E3);

	int cntUp = 0;
	int cntDown = 0;
	double possibleTstart = -999.0;
	double possiblemaxDER = -999.0;
    double possiblesamp1DER = -999.0;
        
    double sum_samp1DER;
    int limitMin, limitMax;
        
    int nodetectSecondaries = 1;

    //cout<<"adaptativethreshold: "<<adaptativethreshold<<endl;

    // It looks for &tstartgsl,&qualitygsl, &maxDERgsl,&samp1DERgsla pulse
    // If a pulse is found (foundPulse==true) => It looks for another pulse
    do
    {
        foundPulse = false;
            
        // It looks for a pulse since the beginning (or the previous pulse) to the end of the record
        while ((i < szRw-1) && (nodetectSecondaries == 1))
        {
            if (foundPulse == false)
            {
                // The condition to detect a pulse is that the adjustedDerivative was over the threshold at least nSamplesUp consecutive samples
                if (gsl_vector_get(der,i) > adaptativethreshold)
                {
                    cntUp++;
                    if (cntUp == 1)
                    {
                        possibleTstart = i;
                        possiblemaxDER = gsl_vector_get(der,i);
                        possiblesamp1DER = gsl_vector_get(der,i);
                    }
                    //else if (cntUp == nSamplesUp)
                    if (cntUp == nSamplesUp)
                    {
                        if (*numberPulses == maxPulsesPerRecord)
                        {
                            sprintf(valERROR,"%d",__LINE__+5);
                            string str(valERROR);
                            message = "Found pulses in record>'EventListSize'(input parameter) => Change EventListSize or check if the threshold is too low => Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                            str.clear();
                            EP_PRINT_ERROR(message,EPFAIL);
                        }
                        gsl_vector_set(*maxDERgsl,*numberPulses,possiblemaxDER);
                        gsl_vector_set(*tstartgsl,*numberPulses,possibleTstart);
                        gsl_vector_set(*samp1DERgsl,*numberPulses,possiblesamp1DER);
                        //cout<<"i: "<<i<<endl;
                        //cout<<"gsl_vector_get(*tstartgsl,*numberPulses): "<<gsl_vector_get(*tstartgsl,*numberPulses)<<endl;
                        //cout<<"gsl_vector_get(*samp1DERgsl,*numberPulses): "<<gsl_vector_get(*samp1DERgsl,*numberPulses)<<endl;
                            
                        // Average of the first 4 samples of the derivative
                        sum_samp1DER = 0.0;
                        limitMin = 0;
                        limitMax = 3;
                        for (int index_samp1DER=limitMin;index_samp1DER<=limitMax;index_samp1DER++)
                        {
                            if (gsl_vector_get(*tstartgsl,*numberPulses)+index_samp1DER > szRw-1)
                            {
                                limitMax = index_samp1DER-1;
                                limitMin = limitMax-3;
                            }
                        }
                            
                        for (int index_samp1DER=limitMin;index_samp1DER<=limitMax;index_samp1DER++)
                        {
                            sum_samp1DER = sum_samp1DER + gsl_vector_get(der,gsl_vector_get(*tstartgsl,*numberPulses)+index_samp1DER);
                            //cout<<index_samp1DER<<" "<<gsl_vector_get(der,gsl_vector_get(*tstartgsl,*numberPulses)+index_samp1DER)<<" "<<sum_samp1DER<<endl;
                        }
                        gsl_vector_set(*samp1DERgsl,*numberPulses,sum_samp1DER/4.0);
                        //cout<<"-1AVG4SD: "<<gsl_vector_get(*samp1DERgsl,*numberPulses)<<endl;
                            
                        if (possibleTstart == 0)	gsl_vector_set(*flagTruncated,*numberPulses,1);
                        *numberPulses = *numberPulses +1;
                        foundPulse = true;
                        cntUp = 0;
                        nodetectSecondaries = reconstruct_init->detectSP;
                    }
                    cntDown = 0;
                }
                else cntUp = 0;
            }
            else
            {
                if (gsl_vector_get(der,i) > gsl_vector_get(*maxDERgsl,*numberPulses-1))
                {
                    gsl_vector_set(*maxDERgsl,*numberPulses-1,gsl_vector_get(der,i));
                }
                else if (gsl_vector_get(der,i) < adaptativethreshold)
                {
                    cntUp = 0;
                    cntDown++;
                    if (cntDown == nSamplesDown) // nSamplesDown sample under the threshold in order to look for another pulse
                    {
                        foundPulse = false;
                        cntDown = 0;
                    }
                }
                else if (gsl_vector_get(der,i) > adaptativethreshold)
                {
                    cntDown = 0;
                }
            }
            i++;
        }
    } while (foundPulse == true);

    message.clear();
    
	return (EPOK);
}
/*xxxx end of SECTION 17 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 18 ************************************************************
* noDetect function: This function runs if the starting times of the pulses are given as input parameters (tstartPulse1 != 0).
*                    It finds the maximum of the derivative of each pulse and the average of the first 4 samples of the derivative.
*
* Parameters:
* - der: First derivative of the (low-pass filtered) record
* - reconstruct_init: Structure containing all pointers and values required for the reconstruction stage
*                     This function uses 'maxDERs', 'tstartPulse1', 'tstartPulse2' and 'tstartPulse3'
* - numberPulses: Number of pulses
* - tstartgsl: Pulses start times (samples)
* - flagTruncated: Flag indicating whether the pulse is truncated
*                  (only initially truncated pulses are classified in this function)
* - maxDERgsl: Maximum value of the derivative of each pulse
* - samp1DERgsl: Average of the first 4 samples of the derivative of the event
* - num_previousDetectedPulses: Number of previously detected pulses (used to obtain the correct index from tstartPulse1_i when tstartPulse1=nameFile)
* - samprate: Sampling rate
* - tstartRecord: Start time of the record (used to compute absolute times)
******************************************************************************/
int noDetect(gsl_vector *der, ReconstructInitSIRENA *reconstruct_init, int *numberPulses, gsl_vector **tstartgsl, gsl_vector **flagTruncated, gsl_vector **maxDERgsl, gsl_vector **samp1DERgsl, long num_previousDetectedPulses, double samprate, double tstartRecord)
//int noDetect(gsl_vector *der, ReconstructInitSIRENA *reconstruct_init, int *numberPulses, gsl_vector **tstartgsl, gsl_vector **flagTruncated, gsl_vector **maxDERgsl, gsl_vector **samp1DERgsl)
{
    string message="";
    char valERROR[256];

    gsl_vector_view temp;

    int sizeRecord = der->size;
    double sum_samp1DER;

    int pulse_length_ToSubtract = 100; // Instead of using pulse_length, because the results are equal
    gsl_vector *modelToSubtract = gsl_vector_alloc(pulse_length_ToSubtract);

    gsl_vector *tstartPulsei = gsl_vector_alloc(3);
    double tstartPulse1_seconds = gsl_vector_get(reconstruct_init->tstartPulse1_i,num_previousDetectedPulses);
    int tstartPulse1_samples;
    if ((strcmp(reconstruct_init->EnergyMethod,"I2R") == 0) || (strcmp(reconstruct_init->EnergyMethod,"I2RALL") == 0) || (strcmp(reconstruct_init->EnergyMethod,"I2RNOL") == 0) || (strcmp(reconstruct_init->EnergyMethod,"I2RFITTED") == 0))
    {
        tstartPulse1_samples = ceil((tstartPulse1_seconds-tstartRecord)*samprate)-1;
    }
    else
    {
        tstartPulse1_samples = ceil((tstartPulse1_seconds-tstartRecord)*samprate);
    }
    gsl_vector_set(tstartPulsei,0,tstartPulse1_samples);
    gsl_vector_set(tstartPulsei,1,reconstruct_init->tstartPulse2);
    gsl_vector_set(tstartPulsei,2,reconstruct_init->tstartPulse3);

    gsl_vector_set_zero(*flagTruncated);

	if (reconstruct_init->tstartPulse2 == 0) 	*numberPulses = 1;
	else if (reconstruct_init->tstartPulse3 == 0) 	*numberPulses = 2;
	else						*numberPulses = 3;

    for (int i=0;i<*numberPulses;i++)
    {
        gsl_vector_set(*tstartgsl,i,gsl_vector_get(tstartPulsei,i));
            
        if (i != *numberPulses-1)
        {
            if ((gsl_vector_get(tstartPulsei,i) < 0) || (gsl_vector_get(tstartPulsei,i) > sizeRecord-2)
                || (gsl_vector_get(tstartPulsei,i+1)-gsl_vector_get(tstartPulsei,i) < 1) || (gsl_vector_get(tstartPulsei,i+1)-gsl_vector_get(tstartPulsei,i) > sizeRecord-gsl_vector_get(tstartPulsei,i)))
            {
                sprintf(valERROR,"%d",__LINE__+5);
                string str(valERROR);
                message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                str.clear();
                EP_PRINT_ERROR(message,EPFAIL);
            }
            temp = gsl_vector_subvector(der,gsl_vector_get(tstartPulsei,i),gsl_vector_get(tstartPulsei,i+1)-gsl_vector_get(tstartPulsei,i));
        }
        else
        {
            if ((gsl_vector_get(tstartPulsei,i) < 0) || (gsl_vector_get(tstartPulsei,i) > sizeRecord-2)
                || (sizeRecord-gsl_vector_get(tstartPulsei,i) < 1) || (sizeRecord-gsl_vector_get(tstartPulsei,i) > sizeRecord-gsl_vector_get(tstartPulsei,i)))
            {
                sprintf(valERROR,"%d",__LINE__+5);
                string str(valERROR);
                message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                str.clear();
                EP_PRINT_ERROR(message,EPFAIL);
            }
            temp = gsl_vector_subvector(der,gsl_vector_get(tstartPulsei,i),sizeRecord-gsl_vector_get(tstartPulsei,i));
        }

        if (i == 0)
        {
            gsl_vector_set(*maxDERgsl,i,gsl_vector_max(&temp.vector));
            gsl_vector_set(*samp1DERgsl,i,gsl_vector_get(der,gsl_vector_get(tstartPulsei,i)));

            // Average of the first 4 samples of the derivative
            sum_samp1DER = 0.0;
            for (int index_samp1DER=0;index_samp1DER<4;index_samp1DER++)
            {
                sum_samp1DER = sum_samp1DER + gsl_vector_get(der,gsl_vector_get(tstartPulsei,i)+index_samp1DER);

            }
            gsl_vector_set(*samp1DERgsl,i,sum_samp1DER/4.0);
            //cout<<"samp1DERgsl/4: "<<gsl_vector_get(*samp1DERgsl,i)<<endl;
        }
        else
        {
            if (find_model_maxDERs(gsl_vector_get(*maxDERgsl,i-1), reconstruct_init, &modelToSubtract))
            {
                message = "Cannot run find_model routine for pulse i=" + boost::lexical_cast<std::string>(i) + " when newPulses = 1";
                EP_PRINT_ERROR(message,EPFAIL);return(EPFAIL);
            }

            if ((gsl_vector_get(*tstartgsl,i-1) < 0) || (min(gsl_vector_get(*tstartgsl,i-1)+pulse_length_ToSubtract,(double) sizeRecord)-1 > der->size-1))
            {
                sprintf(valERROR,"%d",__LINE__+7);
                string str(valERROR);
                message = "Setting i-th element of vector out of range in line " + str + " (" + __FILE__ + ")";
                str.clear();
                EP_PRINT_ERROR(message,EPFAIL);
            }

            for (int j=gsl_vector_get(*tstartgsl,i-1);j<min(gsl_vector_get(*tstartgsl,i-1)+pulse_length_ToSubtract,(double) sizeRecord);j++)
            {
                gsl_vector_set(der,j,gsl_vector_get(der,j)-gsl_vector_get(modelToSubtract,j-gsl_vector_get(*tstartgsl,i-1)));
            }

            if (i != *numberPulses-1)
            {
                if ((gsl_vector_get(tstartPulsei,i) < 0) || (gsl_vector_get(tstartPulsei,i) > der->size-2)
                    || (gsl_vector_get(tstartPulsei,i+1)-gsl_vector_get(tstartPulsei,i) < 1) || (gsl_vector_get(tstartPulsei,i+1)-gsl_vector_get(tstartPulsei,i) > der->size-gsl_vector_get(tstartPulsei,i)))
                {
                    sprintf(valERROR,"%d",__LINE__+5);
                    string str(valERROR);
                    message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                    str.clear();
                    EP_PRINT_ERROR(message,EPFAIL);
                }
                temp = gsl_vector_subvector(der,gsl_vector_get(tstartPulsei,i),gsl_vector_get(tstartPulsei,i+1)-gsl_vector_get(tstartPulsei,i));
            }
            else
            {
                if ((gsl_vector_get(tstartPulsei,i) < 0) || (gsl_vector_get(tstartPulsei,i) > der->size-2)
                    || (sizeRecord-gsl_vector_get(tstartPulsei,i) < 1) || (sizeRecord-gsl_vector_get(tstartPulsei,i) > der->size-gsl_vector_get(tstartPulsei,i)))
                {
                    sprintf(valERROR,"%d",__LINE__+5);
                    string str(valERROR);
                    message = "View goes out of scope the original vector in line " + str + " (" + __FILE__ + ")";
                    str.clear();
                    EP_PRINT_ERROR(message,EPFAIL);
                }
                temp = gsl_vector_subvector(der,gsl_vector_get(tstartPulsei,i),sizeRecord-gsl_vector_get(tstartPulsei,i));
            }

            gsl_vector_set(*maxDERgsl,i,gsl_vector_max(&temp.vector));
            // Average of the first 4 samples of the derivative
            sum_samp1DER = 0.0;
            for (int index_samp1DER=0;index_samp1DER<4;index_samp1DER++)
            {
                sum_samp1DER = sum_samp1DER + gsl_vector_get(&temp.vector,gsl_vector_get(tstartPulsei,i)+index_samp1DER);
            }
            gsl_vector_set(*samp1DERgsl,i,sum_samp1DER/4.0);
        }
    }

    message.clear();
        
    return (EPOK);
}
/*xxxx end of SECTION 18 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 19 ************************************************************
 * offsetAveragingFilter function: This function modifies the input vector in place by subtracting the mean of the previous N values
 *                               at a given offset. If there are not enough previous values, the value remains unchanged.
 *                               Returns 0 on success, 1 on parameter or memory error.
 *
 *   For each index i >= N + offset:
 *
 *      mean = (1/N) * SUM_{k = i - offset - N}^{i - offset - 1} x_k
 *      x_i  =>†’  x_i - mean
 *
 *   For i < N + offset, the value x_i is left unchanged.
 *
 * Examples:
 *   - offset = 0, N = 2:
 *       mean = (x_{i-2} + x_{i-1}) / 2
 *       x_i  =>†’ x_i - mean
 *
 *   - offset = 3, N = 2:
 *       mean = (x_{i-5} + x_{i-4}) / 2
 *       x_i  =>†’ x_i - mean
 *
 * Parameters:
 * - invector: Input/Output GSL vector (input vector/output vector)
 * - N: box-car length
 * - offset: number of samples to skip before averaging
 ******************************************************************************/
int offsetAveragingFilter(gsl_vector **invector, int N, int offset)
{
    if (invector == NULL || *invector == NULL)
        return 1; // Invalid input

        if (N != 0)
        {
            size_t len = (*invector)->size;

            // Create a temporary copy of the input vector to preserve original values for averaging
            gsl_vector* temp = gsl_vector_alloc(len);
            if (!temp) return 1; // Memory allocation failure

            gsl_vector_memcpy(temp, *invector);

            for (size_t i = 0; i < len; ++i) {
                double value = gsl_vector_get(temp, i);

                if (i >= (size_t)(N + offset)) {
                    // Compute the mean of N samples at the specified offset
                    double mean = gsl_stats_mean(
                        temp->data + temp->stride * (i - offset - N),
                                                 temp->stride,
                                                 N
                    );
                    gsl_vector_set(*invector, i, value - mean);
                } else {
                    // Not enough previous values: leave the value unchanged
                    gsl_vector_set(*invector, i, value);
                }
            }

            gsl_vector_free(temp);
        }

        return EPOK;  // Success
}
/*xxxx end of SECTION 19 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 20 ************************************************************
 * smoothDerivative_causal function: This function applies the smooth derivative to the input vector
 *                                   (kernel coefficients applied only to past temporal values to ensure causality)
 *
 * Parameters:
 * - invector: Input/Ouput GSL vector (input vector/smooth differentiated input vector)
 * - N: box-car length (it must be an even number)
 ******************************************************************************/
int smoothDerivative_causal(gsl_vector **invector, int N)
{
    if (N <= 0) {
        std::string message = "In smoothDerivative_causal, N must be > 0";
        EP_PRINT_ERROR(message, EPFAIL);
        return EPFAIL;
    }

    size_t n = (*invector)->size;
    //cout<<"(*invector)->size0: "<<(*invector)->size<<endl;

    // Create filter: first half -1, second half +1
    std::vector<double> filter(N, 0.0);
    int half = N / 2;
    for (int i = 0; i < half; ++i) filter[i] = -1.0;
    for (int i = half; i < N; ++i) filter[i] = 1.0;

    gsl_vector *newvec = gsl_vector_alloc(n);
    if (!newvec) return EPFAIL;

    // Apply filter from index N-1 to n-1
    for (size_t i = N - 1; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < N; ++j) {
            sum += filter[j] * gsl_vector_get(*invector, i - N + 1 + j);
        }
        gsl_vector_set(newvec, i, sum);
    }

    // Fill first N-1 values with zero (not enough history)
    for (size_t i = 0; i < N - 1; ++i) {
        gsl_vector_set(newvec, i, 0.0);
    }

    //cout<<"(*invector)->size1: "<<(*invector)->size<<endl;
    //gsl_vector_free(*invector);
    //*invector = newvec;
    gsl_vector_memcpy(*invector,newvec);
    gsl_vector_free(newvec);

    return EPOK;
}
/*xxxx end of SECTION 20 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 21 ************************************************************
 * generic_causalDerivative function: Applies a causal convolution filter to the input vector using the provided kernel.
 * The kernel is applied only to past and current samples, ensuring causality.
 *
 * For indices i < kernel_size-1, the output is set to 0 (not enough past samples).
 *
 * Parameters:
 * - invector: Input/Ouput GSL vector (input vector/differentiated input vector)
 * - kernel: GSL vector containing the filter coefficients (length = filter size).
 ******************************************************************************/
int generic_causalDerivative(gsl_vector **invector, const gsl_vector *kernel)
{
    if (invector == NULL || *invector == NULL || kernel == NULL) {
        std::string message = "In generic_causalDerivative(, invalid input vectors";
        EP_PRINT_ERROR(message, EPFAIL);
        return EPFAIL;
    }

    size_t n = (*invector)->size;
    size_t ksize = kernel->size;

    gsl_vector *newvec = gsl_vector_alloc(n);
    if (!newvec) return EPFAIL;

    // Apply convolution causally
    for (size_t i = 0; i < n; ++i) {
        if (i + 1 < ksize) {
            gsl_vector_set(newvec, i, 0.0);  // Not enough history
        } else {
            double sum = 0.0;
            for (size_t j = 0; j < ksize; ++j) {
                double coeff = gsl_vector_get(kernel, j);
                double value = gsl_vector_get(*invector, i - ksize + 1 + j);
                sum += coeff * value;
            }
            gsl_vector_set(newvec, i, sum);
        }
    }

    // Copy result back into input vector
    gsl_vector_memcpy(*invector, newvec);
    gsl_vector_free(newvec);

    return EPOK;
}
/*xxxx end of SECTION 21 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/

/***** SECTION 22 ************************************************************
 * kernelNOcausal function:
 *
 * Parameters:
 * - invector: Input/Ouput GSL vector (input vector/differentiated input vector)
 ******************************************************************************/
int kernelNOcausal(gsl_vector **invector)
// output = -I_{i-2} - I_{i-1} + I_i + I_{i+1}
// It is NOT causal (i+1)
// Kernel [-1, -1, 1, 1] because IFCA pulse values are opposite to the DEMUX values
{
    if (invector == NULL || *invector == NULL)
        return 1; // Invalid input

        size_t n = (*invector)->size;

    gsl_vector *temp = gsl_vector_alloc(n);
    if (!temp) return 1;

    gsl_vector_memcpy(temp, *invector);

    // Kernel [-1, -1, 1, 1] because IFCA pulse values are opposite to the DEMUX values
    for (size_t i = 2; i < n - 1; ++i) {
        double result = -gsl_vector_get(temp, i - 2)
        - gsl_vector_get(temp, i - 1)
        + gsl_vector_get(temp, i)
        + gsl_vector_get(temp, i + 1);

        gsl_vector_set(*invector, i, result);
    }

    // Manejo de bordes: sin suficientes vecinos â†’ 0
    gsl_vector_set(*invector, 0, 0.0);
    gsl_vector_set(*invector, 1, 0.0);
    gsl_vector_set(*invector, n - 1, 0.0);

    gsl_vector_free(temp);
    return 0; // Success
}
/*xxxx end of SECTION 22 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/


/***** SECTION 23 ************************************************************
 * derivativeProcess function:
 *
 * Parameters:
 * - record:
 * - windowSize:
 * - offset:
 * - mode
 ******************************************************************************/
int derivativeProcess(gsl_vector **record, int windowSize, int offset, DerivativeMode mode)
{
    if (mode == USE_SIMPLE_DERIVATIVE)
    {
        if (differentiate(record, (*record)->size)) return EPFAIL;
    }
    /*else if (mode == USE_SMOOTH_DERIVATIVE)
    {
        int N = n; //box-car length (it must be an even number)
        if (smoothDerivative_causal(&record,N)) return EPFAIL;
    }
    else if (mode == USE_GENERIC_SMOOTH_DERIVATIVE)
    {
        int N = n;
        cont gsl_vector* kernel = gsl_vector_alloc(N);
        gsl_vector_set(kernel,0,k0);
        gsl_vector_set(kernel,1,k1);
        ...
        gsl_vector_set(kernel,n-1,kn-1);
        if (generic_causalDerivative(&record,kernel)) return EPFAIL;
    }*/
    else if (mode == USE_NO_CAUSAL_DERIVATIVE)
    {
        if (kernelNOcausal(record)) return EPFAIL;
    }

    if (offsetAveragingFilter(record, windowSize, offset)) return EPFAIL;

    return 0;
}
/*xxxx end of SECTION 23 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/



/***** SECTION 24 ************************************************************
* boxcarLength function: This function calculates the length (in samples) of the box-car used to low-pass filter
*                        (see 'lpf_boxcar'). It is the common definition used wherever the box-car length is needed.
*
* According to Jan:
* 	sinc(f1)=0.6 where f1=1/(2pi*scaleFactor)
*	sinc(0.5)~0.6 => f1~0.5
*   	sinc(fc)=0, sinc(1)=0 => fc=1
*   	fc=kf1 => fc~2f1
*
* The box-car length is (1/fc)*sampleRate (truncated to an integer) and it is forced to be at least 1 sample
* (a box-car of 1 sample is equivalent to not filtering, e.g. if scaleFactor=0).
*
* Parameters:
* - scaleFactor: Scale factor
* - sampleRate: Sampling frequency (samples per second)
*
* The function returns the box-car length in samples (>= 1).
******************************************************************************/
int boxcarLength (double scaleFactor, int sampleRate)
{
	double cutFreq = 2 * (1/(2*pi*scaleFactor));	// Cut-off frequency (Hz); infinite if scaleFactor=0
	int boxLength = (int) ((1/cutFreq) * sampleRate);

	if (boxLength < 1)	boxLength = 1;

	return (boxLength);
}
/*xxxx end of SECTION 24 xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx*/
