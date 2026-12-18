#!/usr/bin/env python
# fork: DAVID-WS moved from david-d.ncifcrf.gov to davidbioinformatics.nih.gov
# (March 2024; see https://doi.org/10.1093/nar/gkag470). The user's registered
# DAVID email is passed as argv[3] (never hardcoded; --david-email of
# CopraRNA2.pl). Usage: DAVIDWebService_CopraRNA.py <result_csv> <top_n> <email>

import sys
import socket
# fail fast instead of hanging on an unreachable/unresponsive DAVID endpoint
socket.setdefaulttimeout(60)

CopraRNA_result = sys.argv[1]
# amount of top predictions to enrich with
enrichment_count = int(sys.argv[2]) ## edit 2.0.5.1
# registered DAVID email for the web service (authenticate)
david_email = sys.argv[3] if len(sys.argv) > 3 else ""
if not david_email:
    print("DAVID enrichment failed: no email given (use --david-email)",
          file=sys.stderr)
    sys.exit(1)
#print CopraRNA_result

with open(CopraRNA_result) as file:
    CopraRNA_lines = file.readlines()

backgroundList = []
# go through CopraRNA output line by line and extract Entrez Gene Ids
for i in range(1,len(CopraRNA_lines)): # range omits the right boundary
    # split
    curr_line = CopraRNA_lines[i]
    split = curr_line.split(",")
    orgOfIntEntry = split[2]
    if orgOfIntEntry:
        splitOrgOfInt = orgOfIntEntry.split(":")
        entrezID = splitOrgOfInt[1][:-1]
        backgroundList.append(entrezID)

backgroundList = list(map(str,backgroundList))

print ("background:" + str(len(backgroundList)))

inputList = backgroundList[0:enrichment_count] ## edit 2.0.5.1 // dynamic list length
print ("input:" + str(len(inputList)))

inputIds = ",".join(inputList)
#print inputIds
backgroundIds = ",".join(backgroundList)
#print backgroundIds

#sys.exit()

sys.path.append('../')

import logging
import traceback as tb
import suds.metrics as metrics
#from tests import *
from suds import *
from suds.client import Client
from datetime import datetime

errors = 0

#setup_logging()

#logging.getLogger('suds.client').setLevel(logging.DEBUG)

url = 'https://davidbioinformatics.nih.gov/webservice/services/DAVIDWebService?wsdl'
print ('url=%s' % url)
try:
    # create a service client using the wsdl.
    client = Client(url)
    ws = 'https://davidbioinformatics.nih.gov/webservice/services/DAVIDWebService.DAVIDWebServiceHttpSoap11Endpoint/'
    client.wsdl.services[0].setlocation(ws)

    #
    # print the service (introspection)
    #
    print (client)

    #authenticate user email
    auth = client.service.authenticate(david_email)
    print (auth)
    if auth is None or "fail" in str(auth).lower():
        # fork: fail cleanly so the pipeline can skip the DAVID enrichment.
        # Self-service registration: https://davidbioinformatics.nih.gov/
        # webservice/register.htm (organizational email address).
        print ("DAVID enrichment failed: the email '%s' is not registered with "
              "the DAVID web service. Register at "
              "https://davidbioinformatics.nih.gov/webservice/register.htm and "
              "pass the registered email with --david-email; continuing without "
              "DAVID enrichment." % david_email, file=sys.stderr)
        sys.exit(1)

    # add enrichment_count (amount) predicted
    idType = 'ENTREZ_GENE_ID'
    listName = 'make_up'
    listType = 0
    print (client.service.addList(inputIds, idType, listName, listType))

    # add background
    listNameBack = 'back'
    listTypeBack = 1
    print (client.service.addList(backgroundIds, idType, listNameBack, listTypeBack))

    print (client.service.getDefaultCategoryNames())

    ##getChartReport
    #thd=0.1
    #count = 2
    #print client.service.getChartReport(thd, count)

    #getTermClusterReport
    ## edit 2.0.6 changing parameters to high
    overlap = 3
    initialSeed = 2
    finalSeed = 2
    linkage = 0.5
    kappa = 85
    print (client.service.getTermClusterReport(overlap, initialSeed, finalSeed, linkage, kappa))
except Exception as e:
    # DAVID webservice unreachable/dead: report cleanly, signal failure to the
    # CopraRNA pipeline (it then writes a message instead of an enrichment table)
    print ("DAVID enrichment failed: %s" % e, file=sys.stderr)
    sys.exit(1)


