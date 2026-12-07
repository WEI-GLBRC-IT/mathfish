<!DOCTYPE HTML PUBLIC "-//W3C//DTD HTML 4.0 Transitional//EN">
<html>
    <head>
        <meta http-equiv="Content-Type" content="text/html; charset=UTF-8">
        <title>Calculations</title>
        <link href="style.css" rel="stylesheet" type="text/css">

    </head>
    <body>
        <BR>
        <div id = "headimg">
            <img src="images/uwlogo_web_sm_ctr.png" height="100px" ALT="UW-Madison Logo">
        </div>
        <div class="ubercolortabs">
            <ul>
                <li><a href="index.html"><span>HOME</span></a></li>
                <li><a href="helpdocuments.html"><span>HELP</span></a></li>
                <li><a href="download.html"><span>DOWNLOAD</span></a></li>
                <li><a href="link.html"><span>LINKS</span></a></li>
                <li><a href="citation.html"><span>CITATIONS</span></a></li>
                <li><a href="contact.php"><span>CONTACT</span></a></li>
            </ul>
        </div>

        <BR>
        <br><br><div id="vert_menu">
            <!--
   Vertical menu with spans that contain hover description.
   Right-arrow is a separator for users not viewing style.
   Added blank li and span in beginning to fix alignment in IE.
            -->
            <ul id="vert"><li><span></span></li>
                <li id ="selected"><a href="probeaff.html"><strong>General Analysis</strong><span>&rarr;Complete  Analysis for any probe-target pair including reaction &#916;G<sup>o</sup>'s,  &#916;G<sup>o</sup>overall, hybridization efficiency, and formamide dissociation  profile.</span></a></li>

                <li><a href="dgovseries.html"><B>&#916;G<sup>o</sup><sub>overall</sub> Series</B><span>&rarr; Calculate &#916;G<sup>o</sup><sub>overall</sub>values for a series of probes of constant length targeting a given region on the organism of interest</span></a></li>
                <li><a href="deltaG1.html"><B>&#916;G<sup>o</sup><sub>1</sub> Series</B><span>&rarr; Calculate &#916;G<sup>o</sup><sub>1</sub>values for a series of probes of constant length targeting a given region on the organism of interest </span></a></li>
                <li><a href="deltaG2.html"><B>&#916;G<sup>o</sup><sub>2</sub> Series</B><span>&rarr; Calculate &#916;G<sup>o</sup><sub>2</sub>values for a series of probes of constant length targeting a given region on the organism of interest</span></a></li>
                <li><a href="deltaG3.html"><B>&#916;G<sup>o</sup><sub>3</sub> Series</B><span>&rarr; Calculate &#916;G<sup>o</sup><sub>3</sub>values for a series of probes of constant length targeting a given region on the organism of interest</span></a></li>
                <li><a href="mismatch.html">Mismatch Analysis<span>&rarr;Evaluation of mismatch stability and its affect on formamide dissociation for given probe, perfect match target, and mismatched target triplet.</span></a></li>
                <li><a href="formamide.html">Formamide Curve Generator<span>&rarr;Derivation of formamide dissociation profiles for multiple probe/target pairs.</span></a></li>
                <li><a href="competitor.html">Competitor Analysis<span>&rarr;The effect of a competitor oligo on the formamide dissociation profile of the probe with both target and non-target.</span></a></li>
            </ul><ul id="vert2">
            </ul><ul id="vert2">
                <li><a href="helpdocuments.html">Help<span>&rarr; Guidelines for mathFISH</span></a></li>
                <li><a href="link.html">Links<span>&rarr; Links to useful websites</span></a></li>
                <li><a href="citation.html">Citations<span>&rarr;List of Citations</span></a></li>
                <li><a href="contact.php">Contact Us<span>&rarr; Give us your valuable feedback</span></a></li>
            </ul>
        </div>

<?php // echo "88"; ?>        <script language="JavaScript">
            <!--
            warn();
            -->
        </script>
		<div id="content">

<?php
$var2len = [
    'ipprobesequence' => 50,
    'organism' => 3500,
];

foreach ($var2len as $var => $maxlen) {
    if (isset($_POST[$var]) && (!is_string($_POST[$var]) || strlen($_POST[$var]) > $maxlen)) {
        echo "Long sequence error!! $var is not allowed to be longer than $maxlen";
        exit;
    }
}

// Server-side input checks: the browser form's rules, for requests sent without the form (inputchecks.php).
require_once 'inputchecks.php';
mf_require_numbers(['T', 'NA', 'Po']);
mf_require_na_range();
mf_require_present(['organism']);
mf_require_choice('entry', ['t', 's', 'p']);
mf_require_choice('targetmolecule', ['ssu', 'lsu', 'other']);
mf_require_choice('domain', ['a', 'b', 'e'], ($_POST['targetmolecule'] ?? '') !== 'other');
if ($_POST['entry'] === 't') {
    mf_require_numbers(['ts1', 'ts2']);
    mf_require_site_inside('organism', 'ts1', 'ts2', 0);
} elseif ($_POST['entry'] === 's') {
    mf_require_present(['iptargetsequence']);
} else {
    mf_require_present(['ipprobesequence']);
}
mf_require_iupac(['ipprobesequence', 'iptargetsequence']);
?>

            <H2> RESULTS : General Analysis </H2>


<?php 
include 'PHPfunctions.php';
$dummy=shell_exec('python3 cleanup.py');
//echo "185"; 
$varNames = ['T', 'NA','Po','entry','ts1','ts2','iptargetsequence','ipprobesequence','targetmolecule', 'domain','organism'];

// Generate a random string for the file name
$randomString = generateRandomString();

// Construct the file path
$filePath = "userFiles/inputVars_" . $randomString . ".txt";

// Open the file for writing
$file = fopen($filePath, "w");

// Loop over variables
foreach ($varNames as $varName) {
	fwrite($file, "VAR_" . $varName . "\n");
    if (isset($_POST[$varName])) {		
        // Sanitize the input before writing to the file
        $sanitizedInput = fstripCommandTricks($_POST[$varName]);
		fwrite($file, $sanitizedInput . "\n");
    } else {
		fwrite($file, "NA\n");
	}
}

// Close the file
fclose($file);

// Run python
$cmd='python3 general.py "'.$randomString.'"';
$output=shell_exec($cmd);
// echo $cmd."<br>";
// echo $output;

// Collect the output
$filePath = "userFiles/outputVars_".$randomString. ".txt";

if (!file_exists($filePath) || filesize($filePath) == 0) {
    echo "<span style='font-size: 14px; color: red;'>Error encountered. Please email the developer with code: <b>$randomString</b></span>";
    exit;
}
$content = file_get_contents($filePath);
$vars = explode(";", $content);

// A short result means the script failed part-way; PHP 8 warns on missing keys.
if (count($vars) < 9) {
    echo "<span style='font-size: 14px; color: red;'>Error encountered. Please email the developer with code: <b>$randomString</b></span>";
    exit;
}

// echo $vars[0]."<br>";
// echo $vars[1]."<br>";
?>
            <div id ="alignment">
                <font face= "Courier New" size ="4">
                    PROBE ALIGNMENT :<br><br>
					<?php echo $vars[0]; ?>
                    <br>
                </font>
            </div>

<?php // echo "216"; ?>            

                <div class="help">
<?php // echo "268"; ?>
<?php // echo "269"; ?>
<?php // echo "270"; ?>
                    <br><?php 
					if ((int)$vars[1] > 1) {
						echo "This probe has ".$vars[1]." mismatches to the target.<br>"; 
					}elseif ((int)$vars[1] == 1){
						echo "This probe has one mismatch to the target.<br>"; 
					}else{
						echo "";
					}
					?>
                    <br> 
                </div>

			<div id="warning" style="font-size: small; font-family: 'Courier New', Courier, monospace;">
                <div class="help">
                    <!-- <br> See <a href="helpdocuments.html#mismatch%20analysis" target="_blank">help</a> for the interpretation of results. -->
					<?php echo $vars[8]; ?>
					<br><br>
                </div>
            </div>


<?php // echo "276"; ?>
            <div id="warning" style="clear: both;">
				<H3>Thermodynamic Descriptors</H3>
                    <table border="2" align="left" >
                        <tr>
                            <td><B>&#916;G<sup>o</sup><sub>1</sub></B></td>
							<?php echo "<td>".$vars[2]."&nbsp;kcal/mol</td>"; ?>
                        </tr>
                        <tr>
                            <td><B>&#916;G<sup>o</sup><sub>2</sub></B></td>
							<?php echo "<td>".$vars[3]."&nbsp;kcal/mol</td>"; ?>
                        </tr>
                        <tr>
                            <td><B>&#916;G<sup>o</sup><sub>3</sub></B></td>
							<?php echo "<td>".$vars[4]."&nbsp;kcal/mol</td>"; ?>
                        </tr>
                        <tr>
                            <td><B>&#916;G<sup>o</sup><sub>overall</sub></B></td>
							<?php echo "<td>".$vars[5]."&nbsp;kcal/mol</td>"; ?>
                        </tr>
                        <tr>
                            <td><B>[FA]<sub>m</sub>*</B></td>
							<?php echo "<td>".$vars[7]."&nbsp;%</td>"; ?>
                        </tr>
                        <tr>
                            <td><B>Hybridization Efficiency**</B></td>
							<?php echo "<td>".$vars[6]."</td>"; ?>
                        </tr>
                </table>
            </div>

    <div id="footnote" style="clear: both;padding-top: 8px;">
        * Melting formamide concentration<br>
        ** At 0% formamide
    </div>

            <br><BR>
            &nbsp;&nbsp;&nbsp;&nbsp; <B><FONT color = BLUE size = 5 > HYBRIDIZATION EFFICIENCY CURVE
            <BR></FONT></B>
			<?php // echo "326"; ?><?php // echo "405"; ?>
			<?php
                $imagePath = "userFiles/heplot_" . $randomString . ".png";
                
                if (file_exists($imagePath)) {
                    echo '<img src="' . $imagePath . '" alt="Hybridization Efficiency Curve" />';
                } else {
                    echo '<p>Image not found!</p>';
                }
            ?>
			
            <br><br>

				<div id="chart_div"></div>

            <BR><B><BR><FONT color = BLUE size = 5 >
            &nbsp;&nbsp;&nbsp;&nbsp;FORMAMIDE CURVE</FONT></B>
            <BR>
<?php // echo "415"; ?><?php // echo "460"; ?>
			<?php
                $imagePath = "userFiles/faplot_" . $randomString . ".png";
                
                if (file_exists($imagePath)) {
                    echo '<img src="' . $imagePath . '" alt="Formamide Curve" />';
                } else {
                    echo '<p>Image not found!</p>';
                }
            ?>

            <br><br>


			 <!-- Button to download the already generated CSV file -->
			<form action="userFiles/facurve_<?php echo $randomString; ?>.csv" method="GET">
				<button type="submit">Download as CSV</button>
			</form>

            <br>
            <br>
        </div>

        <BR>
        <BR>
        <BR><BR><BR><BR><BR>
        <B>


        </B>


    </body>
</html>

