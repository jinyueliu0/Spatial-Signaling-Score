numROIs = roiManager("count");

//1.list in the same order as in ROIManager
groupnum=newArray(1,10,11,12,13,14,2,3,4,5,6,7,8,9);
//2.specify which dataset you are using
ds='219_spotsize4'
file=File.open("V:\\GIS\\AEH\\V4concat\\TemplateMatching\\coords\\coords"+ds+".txt");
//3.same order as 1.
print(file, "1,10,11,12,13,14,2,3,4,5,6,7,8,9\n");
for(i=0; i<numROIs;i++) {// loop through ROIs
	roiManager("Select", i);
	getSelectionCoordinates(x, y);//if the ROI is a multipoint ROIs x and y are arrays
	print("\n----------ROI "+i);
	print("x-array size: "+x.length);
	print("y-array size: "+y.length);
	print("");
	print(file, "group"+groupnum[i]+"\n");
	print(file, "x-array size: "+x.length+"\n");
	print(file, "y-array size: "+y.length+"\n");
	print(file, ""+"\n");
	
	for (j=0; j<x.length; j++) {
		print("x"+j+" coordinate: "+x[j]);
		print("y"+j+" coordinate: "+y[j]);
		//save coords in file
		print(file, "x"+j+" "+x[j]+"\n");
		print(file, "y"+j+" "+y[j]+"\n");
	}

}



